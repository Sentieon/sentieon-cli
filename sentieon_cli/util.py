"""
Utility functions
"""

import argparse
from enum import Enum
import gzip
import logging
from importlib.metadata import PackageNotFoundError, version
import multiprocessing as mp
import os
import pathlib
import re
import shutil
import subprocess as sp
import sys
import tempfile
import time
from typing import (
    IO,
    Callable,
    Dict,
    Iterable,
    List,
    Mapping,
    Optional,
    Tuple,
    Union,
)

import packaging.version

from .logging import get_logger

try:
    __version__ = version("sentieon_cli")
except PackageNotFoundError:
    __version__ = "0.0.0"

logger = get_logger(__name__)

PRELOAD_SEP = r":| "
PRELOAD_SEP_PAT = re.compile(PRELOAD_SEP)

NUMA_NODE_PAT = re.compile(r"^NUMA node. CPU\(s\):\s+(?P<cpus>.*)$")

_UNSAFE = re.compile(r"[^A-Za-z0-9._-]")

# The first two bytes of a gzip (and so of a BGZF) file
GZIP_MAGIC = b"\x1f\x8b"


class SampleSex(Enum):
    FEMALE = 1
    MALE = 2
    UNKNOWN = 3


def sample_sex_arg(value: str) -> SampleSex:
    """Parse the `--sample_sex` argument"""
    sex = value.strip().lower()
    if sex == "male":
        return SampleSex.MALE
    if sex == "female":
        return SampleSex.FEMALE
    raise argparse.ArgumentTypeError(
        f"invalid sample sex '{value}'. Please supply 'male' or 'female'"
    )


def cnvscope_sex_args(
    sample_sex: Optional[SampleSex],
    par_bed: Optional[pathlib.Path],
) -> Tuple[Optional[str], Optional[pathlib.Path]]:
    """The CNVscope `--sex` and `--par` arguments for a sample.

    Male samples are called with the pseudo-autosomal regions (PAR) BED
    file. Female samples do not need a PAR BED file. When the sample sex
    is not known, both arguments are omitted and the caller supplies
    assumed sex chromosome ploidies instead (`unknown_sex_blocks`).
    """
    if sample_sex is SampleSex.MALE:
        return ("M", par_bed)
    if sample_sex is SampleSex.FEMALE:
        return ("F", None)
    logger.warning(
        "Sex estimation failed: the sample sex could not be determined "
        "from read coverage. CNV calling is proceeding with assumed sex "
        "chromosome ploidies: two copies of chrX, and one copy of chrY "
        "outside the pseudo-autosomal regions (PAR). Supply "
        "`--sample_sex` for sex-aware CNV calling."
    )
    return (None, None)


def unknown_sex_blocks(
    contig_lengths: Mapping[str, int],
    par_bed: Optional[pathlib.Path],
) -> List[Tuple[str, int, int, int]]:
    """CNVscope `--blocks` intervals for a sample of unknown sex.

    Each block is (contig, start, end, neutral copy number), 0-based and
    half-open. chrX is diploid and chrY is haploid outside the PAR
    intervals of `par_bed`. Regions without a block, including the chrY
    PAR, keep CNVscope's diploid default. Contigs are named with or
    without the `chr` prefix, following the reference.
    """
    blocks: List[Tuple[str, int, int, int]] = []
    x_contig = next((c for c in ("chrX", "X") if c in contig_lengths), None)
    if x_contig:
        blocks.append((x_contig, 0, contig_lengths[x_contig], 2))
    y_contig = next((c for c in ("chrY", "Y") if c in contig_lengths), None)
    if not y_contig:
        return blocks

    par: List[Tuple[int, int]] = []
    if par_bed:
        with open(par_bed) as fh:
            for line in fh:
                flds = line.split()
                if len(flds) >= 3 and flds[0] == y_contig:
                    par.append((int(flds[1]), int(flds[2])))
    pos = 0
    for start, end in sorted(par):
        if start > pos:
            blocks.append((y_contig, pos, start, 1))
        pos = max(pos, end)
    y_len = contig_lengths[y_contig]
    if pos < y_len:
        blocks.append((y_contig, pos, y_len, 1))
    return blocks


def caller_sex_arg(sample_sex: Optional[SampleSex]) -> str:
    """The `--sex male|female` value for ExpansionHunter and segdup-caller.

    Both tools accept only the two values, so an unknown sample sex
    collapses to "female", unchanged from the previous
    dnascope-pangenome behavior.
    """
    return "male" if sample_sex is SampleSex.MALE else "female"


def sanitize(component: str) -> str:
    """Restrict a path component to filesystem-safe characters"""
    return _UNSAFE.sub("-", component)


def tmp():
    """Create a temporary directory for the current process."""
    tmp_base = os.getenv("SENTIEON_TMPDIR")
    tmp_dir = tempfile.mkdtemp(dir=tmp_base)
    return tmp_dir


def remove_tmp_dir(
    path: Union[str, pathlib.Path], attempts: int = 3, delay: float = 0.5
) -> bool:
    """Remove a temporary directory, retrying and never raising.

    A failed attempt is retried after `delay` seconds, since files created
    while the tree is being removed (such as a macOS `.DS_Store`) make the
    final `rmdir` fail. A directory that is already gone counts as
    removed. When every attempt fails, a warning is logged and False is
    returned.
    """
    last_error: Optional[OSError] = None
    for attempt in range(attempts):
        if attempt:
            time.sleep(delay)
        try:
            shutil.rmtree(path)
            return True
        except FileNotFoundError as err:
            if not os.path.lexists(path):
                return True
            last_error = err
        except OSError as err:
            last_error = err
            logger.debug(
                "Attempt %d to remove the temporary directory %s failed: %s",
                attempt + 1,
                path,
                err,
            )
    logger.warning(
        "Could not remove the temporary directory %s (%s); it can be "
        "deleted manually",
        path,
        last_error,
    )
    return False


def executable_version(cmd: str) -> Optional[packaging.version.Version]:
    """The version reported by `<cmd> --version`.

    Returns `None`, after logging the reason, when the command cannot be
    run or its output is not a version.
    """
    cmd_list: List[str] = cmd.split()
    cmd_list.append("--version")
    try:
        cmd_version_str = (
            sp.check_output(cmd_list).decode("utf-8", "ignore").strip()
        )
    except (sp.CalledProcessError, OSError) as e:
        logger.error(
            "Error: could not determine the version of '%s': %s", cmd, e
        )
        return None
    if cmd_list[0] == "sentieon":
        cmd_version_str = cmd_version_str.split("-")[-1]
    elif cmd_list[0] == "pbsv":
        cmd_version_str = cmd_version_str.split(" ")[1]
    elif cmd_list[0] == "hificnv":
        cmd_version_str = cmd_version_str.split(" ")[1].split("-")[0]
    else:
        # handle, e.g. bcftools which outputs multiple lines.
        cmd_version_str = (
            cmd_version_str.split("\n")[0].split()[-1].split("-")[0]
        )
    try:
        return packaging.version.Version(cmd_version_str)
    except packaging.version.InvalidVersion:
        logger.error(
            "Error: could not parse the version of '%s': '%s'",
            cmd,
            cmd_version_str,
        )
        return None


def check_version(
    cmd: str,
    version: Optional[packaging.version.Version],
) -> bool:
    """Check the version of an executable"""
    cmd_list: List[str] = cmd.split()
    exec_file = shutil.which(cmd_list[0])
    if not exec_file:
        logger.error("Error: no '%s' found in the PATH", cmd)
        return False

    if version is None:
        return True

    cmd_version = executable_version(cmd)
    if cmd_version is None:
        return False
    if cmd_version < version:
        logger.error(
            "Error: the pipeline requires %s version '%s' or later "
            "but %s '%s' was found in the PATH",
            cmd,
            version,
            cmd,
            cmd_version,
        )
        return False
    return True


def require_versions(
    min_versions: Mapping[str, Optional[packaging.version.Version]],
    *,
    skip: bool = False,
) -> None:
    """Exit unless every executable meets its minimum version.

    `check_version` has already logged the reason, so the exit is silent.
    Pass `skip=True` (the pipelines' `--skip_version_check`) to do nothing.

    A `Mapping` rather than a `Dict`, so the module-level
    `*_MIN_VERSIONS` constants -- some of which mypy infers as
    `Dict[str, Version]`, with no `None` entry -- are accepted.
    """
    if skip:
        return
    for cmd, min_version in min_versions.items():
        if not check_version(cmd, min_version):
            sys.exit(2)


def versions_available(
    min_versions: Mapping[str, Optional[packaging.version.Version]],
    *,
    skip: bool = False,
) -> bool:
    """Whether every executable meets its minimum version.

    For optional tools, where a missing or outdated executable skips a step
    rather than ending the run. `skip=True` reports them as available.
    """
    if skip:
        return True
    return all(
        check_version(cmd, min_version)
        for cmd, min_version in min_versions.items()
    )


def path_arg(
    exists: Optional[bool] = None,
    is_dir: Optional[bool] = None,
    is_file: Optional[bool] = None,
    is_fifo: Optional[bool] = None,
) -> Callable[[str], pathlib.Path]:
    """pathlib checked types for argparse"""

    def _path_arg(arg: str) -> pathlib.Path:
        p = pathlib.Path(arg)

        attrs = [exists, is_dir, is_file, is_fifo]
        attr_names = ["exists", "is_dir", "is_file", "is_fifo"]

        for attr_val, attr_name in zip(attrs, attr_names):
            if attr_val is None:  # Skip attributes that are not defined
                continue

            m = getattr(p, attr_name)
            if m() != attr_val:
                raise argparse.ArgumentTypeError(
                    "The supplied path argument needs the attribute"
                    f" {attr_name}={attr_val}, but {attr_name}={m()}"
                )
        return p

    return _path_arg


def library_preloaded(library_name: str) -> bool:
    """Check if a shared library is preloaded through LD_PRELOAD"""
    ld_preload = os.getenv("LD_PRELOAD", "")
    for lib in PRELOAD_SEP_PAT.split(ld_preload):
        lib_base = os.path.basename(lib)
        if library_name in lib_base:
            return True
    return False


def total_memory() -> int:
    """The total memory accounting for cgroup limits"""
    total_mem = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")

    # Attempt to find cgroup limits
    cgroup_mem_limit = 10000 * 1024**3
    cgroup_files = [
        "/sys/fs/cgroup/memory.max",
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
    ]
    for cgroup_file_s in cgroup_files:
        cgroup_file = pathlib.Path(cgroup_file_s)
        if cgroup_file.is_file():
            try:
                cgroup_mem_limit = int(open(cgroup_file).read().rstrip())
            except Exception:
                pass
    total_mem = min(total_mem, cgroup_mem_limit)
    return total_mem


def set_bwt_max_mem(
    total_input_size: int,
    n_alignment_jobs: int = 1,
    override: Optional[str] = None,
) -> str:
    """Set the `bwt_max_mem` environment variable and return its value.

    `override` short-circuits the calculation, for the hidden
    `--bwt_max_mem` argument. Otherwise the value is derived from the
    memory available to the run, the size of the inputs staged in
    memory, and the number of concurrent alignment jobs.
    """
    if override:
        os.environ["bwt_max_mem"] = override
        return override

    total_mem = total_memory()
    total_mem_gb = total_mem / (1024.0**3)
    align_mem_gb = (
        total_mem_gb - 4 - total_input_size / (1024.0**3) * 2.3
    )  # some memory for other system processes
    bwa_mem_gb = max(
        int((align_mem_gb / n_alignment_jobs) - 6), 0
    )  # some memory for other alignment processes
    logger.debug("Setting bwt_max_mem to: %sG", bwa_mem_gb)
    bwt_max_mem = f"{bwa_mem_gb}G"
    os.environ["bwt_max_mem"] = bwt_max_mem
    return bwt_max_mem


def find_numa_nodes() -> List[str]:
    """Find NUMA nodes on the system, if available"""
    numa_nodes = []
    try:
        res = sp.run("lscpu", capture_output=True, text=True)
        for line in res.stdout.split("\n"):
            m = NUMA_NODE_PAT.match(line)
            if m:
                cpus = m.groupdict()["cpus"]
                numa_nodes.append(cpus)
        logger.debug("Identified NUMA nodes: %s", numa_nodes)
    except FileNotFoundError:
        numa_nodes = ["0-" + str(mp.cpu_count() - 1)]
    return numa_nodes


def split_numa_nodes(numa_nodes: List[str]) -> List[str]:
    """Split numa nodes in half"""
    new_numa_nodes = []
    for numa_node in numa_nodes:
        if "," in numa_node:
            ranges = numa_node.split(",")
            mid = len(ranges) // 2
            new_numa_nodes.append(",".join(ranges[:mid]))
            new_numa_nodes.append(",".join(ranges[mid:]))
        else:
            start, end = map(int, numa_node.split("-"))
            mid = (start + end) // 2
            new_numa_nodes.append(f"{start}-{mid}")
            new_numa_nodes.append(f"{mid + 1}-{end}")
    return new_numa_nodes


def split_alignment(cores: int) -> List[str]:
    """split large alignment tasks into smaller parts on large machines"""
    numa_nodes = find_numa_nodes()
    while len(numa_nodes) > 0 and cores / len(numa_nodes) > 64:
        numa_nodes = split_numa_nodes(numa_nodes)
    if cores > 32 and numa_nodes:
        return numa_nodes
    else:
        return []


def parse_rg_line(rg_line: str) -> Dict[str, str]:
    """Parse an @RG line.

    Each tab-separated field after ``@RG`` must be of the form
    ``KEY:VALUE``. Raises ``ValueError`` with the offending token if a
    field lacks the ``KEY:`` prefix (e.g. a bare ``HG002`` instead of
    ``SM:HG002``).
    """
    tags = rg_line.split("\t")[1:]
    parsed: Dict[str, str] = {}
    for tag in tags:
        key, sep, value = tag.partition(":")
        if not sep or not key:
            raise ValueError(
                f"malformed @RG field '{tag}' — expected 'KEY:VALUE' "
                f"(e.g. 'SM:sample')"
            )
        parsed[key] = value
    return parsed


class VcfHeaderError(ValueError):
    """A VCF header could not be read"""


def _open_vcf_text(in_vcf: pathlib.Path) -> IO[str]:
    """Open a VCF for reading, transparently decompressing it.

    The first two bytes decide: a BGZF file is a gzip file, and a VCF is
    routinely named without regard to how it is compressed.
    """
    with open(in_vcf, "rb") as raw:
        compressed = raw.read(len(GZIP_MAGIC)) == GZIP_MAGIC
    if compressed:
        return gzip.open(in_vcf, "rt")
    return open(in_vcf, "rt")


def read_vcf_header(in_vcf: pathlib.Path) -> List[str]:
    """Read the header lines of a VCF file.

    Lines are read until the first one that is not a header line, so the
    body of the file is never touched: the header of a whole-genome
    population VCF parses in milliseconds, with no `bcftools` on the
    PATH and no subprocess.

    Raises:
        VcfHeaderError: the file holds no VCF header, or its header
            could not be decompressed or decoded.
        OSError: the file does not exist or could not be read.
    """
    header: List[str] = []
    try:
        with _open_vcf_text(in_vcf) as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                header.append(line.rstrip("\n"))
                if line.startswith("#CHROM"):
                    break
    except (gzip.BadGzipFile, EOFError, UnicodeDecodeError) as err:
        raise VcfHeaderError(
            f"{in_vcf}: the VCF header could not be read ({err})"
        ) from err
    if not header:
        raise VcfHeaderError(f"{in_vcf}: the file has no VCF header")
    return header


def vcf_id_from_header(header: Iterable[str]) -> Optional[str]:
    """The `##SentieonVcfID` of VCF header lines, `None` when absent"""
    for line in header:
        if line.startswith("##SentieonVcfID="):
            i = line.index("=")
            return line[i + 1 :]  # noqa: E203
    return None


def vcf_id(in_vcf: pathlib.Path) -> Optional[str]:
    """Collect the SentieonVcfID header.

    Returns `None` when the header has no ID and when it could not be
    read at all; an unreadable header is logged.
    """
    try:
        header = read_vcf_header(in_vcf)
    except (VcfHeaderError, OSError) as err:
        logger.error("%s", err)
        return None
    return vcf_id_from_header(header)


def default_pcr_free(
    logger: logging.Logger,
    platform: str,
    *,
    pcr_free: bool,
    pcr_indel_model: Optional[str],
    skip_small_variants: bool,
    pcr_free_platforms: Iterable[str],
) -> bool:
    """The run's `--pcr_free` value, which is always set when the model
    bundle's platform is one of the ``pcr_free_platforms``"""
    if platform.upper() not in {p.upper() for p in pcr_free_platforms}:
        return pcr_free
    if not (pcr_free or pcr_indel_model is not None or skip_small_variants):
        logger.warning(
            f"`--pcr_free` is set automatically with {platform} input."
        )
    return True


def check_expansion_hunter_read_mode(cmd: str = "ExpansionHunter") -> bool:
    """Check for `--read-mode`, which Sentieon's fork adds for single-end data.

    The fork and Illumina's release both report version 5.0.0, so the
    version cannot tell them apart.
    """
    try:
        result = sp.run(
            [cmd, "--help"],
            text=True,
            stdout=sp.PIPE,
            stderr=sp.STDOUT,
        )
    except OSError:
        return False
    return "--read-mode" in result.stdout


def check_kmc_patch(kmc_cmd: str = "kmc") -> bool:
    """Check if the KMC version supports the required patch"""
    # Create a temporary directory for the test
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as temp_dir:
        temp_path = pathlib.Path(temp_dir)
        output_prefix = temp_path / "kmc_test"

        # Test input sequence
        test_input = (
            ">206B4ABXX100825:7:1:1360:6029/1\n"
            "TGATTTTNNNNNNNNNNNTGAAGAACGCACCCATGTTAAAGAGCATGACAAANNNANNACAAGGCTAAGNGGCGNG\n"  # noqa: E501
            ">206B4ABXX100825:7:1:1362:4449/1\n"
            "ATTCCCCNNNNNNNNNNNCCACAGCCGGAGGAGCTGACCAACATCCTGGAGATNTGNAATGTGGTCTTANCCAGNA"  # noqa: E501
        )

        cmd = [
            kmc_cmd,
            "-k29",
            "-m4",
            "-okff",
            "-t1",
            "-fa",
            "/dev/stdin",
            str(output_prefix),
            str(temp_path),
        ]

        try:
            sp.run(
                cmd,
                input=test_input,
                text=True,
                check=True,
                stdout=sp.DEVNULL,
                stderr=sp.DEVNULL,
            )
            return True
        except (sp.CalledProcessError, FileNotFoundError):
            return False
