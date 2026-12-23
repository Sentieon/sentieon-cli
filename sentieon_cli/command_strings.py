"""
This module contains the functions that accept arguments and return the
command strings.
"""

import io
import os
import pathlib
import shlex
import subprocess as sp
import sys
import typing
from typing import Any, Dict, List, Optional, Tuple, Union

from .driver import BaseDriver, Driver, LuaScript, ReadWriter
from .logging import get_logger
from .shell_pipeline import Command, InputProcSub, Pipeline

logger = get_logger(__name__)

# Requested OS pipe-buffer size (bytes) for throughput-bound alignment
# pipelines. Applied best-effort: the kernel caps unprivileged requests at
# fs.pipe-max-size and non-Linux platforms keep their default size.
ALN_PIPE_SIZE = 268435456


def cmd_fai_to_bed(
    fai: pathlib.Path,
    bed: pathlib.Path,
) -> Pipeline:
    cmd = ["awk", "-v", "OFS=\t", "{print $1,0,$2}", str(fai)]
    return Pipeline(Command(*cmd), file_output=bed)


def cmd_bedtools_subtract(
    regions_bed: pathlib.Path,
    phased_bed: pathlib.Path,
    unphased_bed: pathlib.Path,
) -> Pipeline:
    cmd = [
        "bedtools",
        "subtract",
        "-a",
        str(regions_bed),
        "-b",
        str(phased_bed),
    ]
    return Pipeline(Command(*cmd), file_output=unphased_bed)


def cmd_bedtools_intersect(
    out_bed: pathlib.Path,
    in_bed: pathlib.Path,
    restrict_bed: pathlib.Path,
    ref_fai: pathlib.Path,
) -> Pipeline:
    """The parts of `in_bed` inside `restrict_bed`, sorted and merged"""
    intersect_cmd = Command(
        "bedtools",
        "intersect",
        "-a",
        str(in_bed),
        "-b",
        str(restrict_bed),
    )
    sort_cmd = Command("bedtools", "sort", "-faidx", str(ref_fai), "-i", "-")
    merge_cmd = Command("bedtools", "merge")
    return Pipeline(intersect_cmd, sort_cmd, merge_cmd, file_output=out_bed)


def cmd_bedtools_slop(
    in_bed: pathlib.Path,
    out_bed: pathlib.Path,
    ref_fai: pathlib.Path,
    slop_size: int = 0,
) -> Pipeline:
    """Bedtools slop"""
    cmd = [
        "bedtools",
        "slop",
        "-b",
        str(slop_size),
        "-g",
        str(ref_fai),
        "-i",
        str(in_bed),
    ]
    return Pipeline(Command(*cmd), file_output=out_bed)


def cmd_bedtools_cat_sort_merge(
    out_bed: pathlib.Path,
    in_bed: List[pathlib.Path],
    ref_fai: pathlib.Path,
) -> Pipeline:
    """Concat, sort and merge multiple BEDs"""
    cat_cmd = Command("cat", *[str(x) for x in in_bed])
    sort_cmd = Command("bedtools", "sort", "-faidx", str(ref_fai), "-i", "-")
    merge_cmd = Command("bedtools", "merge")
    return Pipeline(cat_cmd, sort_cmd, merge_cmd, file_output=out_bed)


def name(path: typing.Union[str, io.TextIOWrapper, pathlib.Path]) -> str:
    """Return the name of a file that may also be a text-wrapper."""
    if isinstance(path, io.TextIOWrapper):
        return path.name
    elif isinstance(path, pathlib.Path):
        return str(path)
    return path


def cmd_pyexec_vcf_mod_haploid_patch(
    hap1_patch: str,
    hap2_patch: str,
    hap_patt: str,
    tech: str,
    phased_vcf: str,
    cores: int,
    kwargs: Dict[str, Any],
) -> Pipeline:
    """
    merge dnascope and dnascope-hp variants
    """
    if tech.upper() not in ("HIFI", "ONT"):
        raise ValueError(f"Unsupported tech '{tech}', must be 'HIFI' or 'ONT'")

    cmd = f"{sys.executable} {kwargs['vcf_mod_py']} -t {cores} "
    cmd += "haploid_patch "
    cmd += f"--patch1 {hap1_patch} --patch2 {hap2_patch}"
    if tech.upper() == "HIFI":
        cmd += " --hap1 " + hap_patt % (1, "nohp_")
        cmd += " --hap2 " + hap_patt % (2, "nohp_")
    else:
        cmd += f" --phased {phased_vcf}"
    cmd += " --hap1_hp " + hap_patt % (1, "")
    cmd += " --hap2_hp " + hap_patt % (2, "")
    return Pipeline(Command(*shlex.split(cmd)))


def cmd_pyexec_vcf_mod_patch(
    out_vcf: str,
    vcf: str,
    vcf_hp: str,
    cores: int,
    kwargs: Dict[str, Any],
) -> Pipeline:
    """Patch DNAscope and DNAscopeHP VCF files"""

    cmd = [
        sys.executable,
        str(kwargs["vcf_mod_py"]),
        "-t",
        str(cores),
        "patch",
        "--vcf",
        str(vcf),
        "--vcf_hp",
        str(vcf_hp),
        str(out_vcf),
    ]
    return Pipeline(Command(*cmd))


def cmd_pyexec_gvcf_combine(
    reference: pathlib.Path,
    gvcf: str,
    out_vcf: str,
    cores: int,
    kwargs: Dict[str, Any],
) -> Pipeline:
    """Combine gVCF files"""

    cmd1 = Command(
        sys.executable,
        str(kwargs["gvcf_combine_py"]),
        "-t",
        str(cores),
        str(reference),
        gvcf,
        out_vcf,
        "-",
    )
    cmd2 = Command(
        "sentieon",
        "util",
        "vcfconvert",
        "-",
        out_vcf.replace(".vcf.gz", ".g.vcf.gz"),
    )
    return Pipeline(cmd1, cmd2)


def cmd_pyexec_vcf_mod_merge(
    hap1_vcf: str,
    hap2_vcf: str,
    unphased_vcf: str,
    phased_vcf: str,
    phased_bed: str,
    out_vcf: str,
    cores: int,
    kwargs: Dict[str, Any],
) -> Pipeline:
    """Merge haploid VCF files"""

    cmd = [
        sys.executable,
        kwargs["vcf_mod_py"],
        "-t",
        str(cores),
        "merge",
        "--hap1",
        hap1_vcf,
        "--hap2",
        hap2_vcf,
        "--unphased",
        unphased_vcf,
        "--phased",
        phased_vcf,
        "--bed",
        phased_bed,
        out_vcf,
    ]
    return Pipeline(Command(*cmd))


def cmd_pyexec_vcf_mod_haploid_patch2(
    out_vcf: str,
    vcf: str,
    vcf_hp: str,
    cores: int,
    kwargs: Dict[str, Any],
) -> Pipeline:
    """Patch a single pair of haploid DNAscope and DNAscopeHP VCFs"""

    cmd = [
        sys.executable,
        str(kwargs["vcf_mod_py"]),
        "-t",
        str(cores),
        "haploid_patch2",
        "--vcf",
        vcf,
        "--vcf_hp",
        vcf_hp,
        "--patch_vcf",
        out_vcf,
    ]
    return Pipeline(Command(*cmd))


def cmd_pyexec_hybrid_select(
    out_bed: pathlib.Path,
    vcf: pathlib.Path,
    ref_fai: pathlib.Path,
    hybrid_select: pathlib.Path,
    threads: int,
    slop_size: int = 1000,
) -> Pipeline:
    select_cmd = Command(
        sys.executable,
        str(hybrid_select),
        "-v",
        str(vcf),
        "-t",
        str(threads),
        "-",
    )
    view_cmd = Command(
        "bcftools",
        "view",
        "-f",
        "PASS,.",
        "-",
    )
    query_cmd = Command(
        "bcftools",
        "query",
        "-f",
        "%CHROM\\t%POS0\\t%END\\n",
        "-",
    )
    slop_cmd = Command(
        "bedtools",
        "slop",
        "-b",
        str(slop_size),
        "-g",
        str(ref_fai),
        "-i",
        "-",
    )
    return Pipeline(
        select_cmd,
        view_cmd,
        query_cmd,
        slop_cmd,
        file_output=out_bed,
    )


def cmd_pyexec_hybrid_anno(
    out_vcf: pathlib.Path,
    vcf: pathlib.Path,
    bed: pathlib.Path,
    hybrid_anno: pathlib.Path,
    threads: int,
    stream: bool = False,
) -> Pipeline:
    """Annotate the hybrid calls with their long-read haplotype count

    With `stream`, the script writes uncompressed VCF that
    `sentieon util vcfconvert` compresses and indexes, rather than
    compressing and indexing every record in its own parent process.
    """
    cmd = [
        sys.executable,
        str(hybrid_anno),
        "-v",
        str(vcf),
        "-b",
        str(bed),
        "-t",
        str(threads),
    ]
    if not stream:
        return Pipeline(Command(*cmd, str(out_vcf)))
    return Pipeline(
        Command(*cmd, "-"),
        Command("sentieon", "util", "vcfconvert", "-", str(out_vcf)),
    )


def cmd_pyexec_gvcf_clip(
    out_gvcf: pathlib.Path,
    gvcf: pathlib.Path,
    regions_bed: pathlib.Path,
    reference: pathlib.Path,
    gvcf_clip: pathlib.Path,
    threads: int,
    exclude: bool = False,
) -> Pipeline:
    """Restrict a gVCF to the BED regions, or with `exclude` to the
    positions outside them, clipping reference blocks at the boundaries

    The script writes uncompressed VCF that `sentieon util vcfconvert`
    compresses and indexes, rather than compressing and indexing every
    record in its own parent process.
    """
    cmd = [
        sys.executable,
        str(gvcf_clip),
        "-v",
        str(gvcf),
        "-b",
        str(regions_bed),
        "-r",
        str(reference),
        "-t",
        str(threads),
    ]
    if exclude:
        cmd.append("--exclude")
    return Pipeline(
        Command(*cmd, "-"),
        Command("sentieon", "util", "vcfconvert", "-", str(out_gvcf)),
    )


def cmd_pyexec_sad_lad_update(
    out_vcf: pathlib.Path,
    in_vcf: pathlib.Path,
    sad_lad_update: pathlib.Path,
    threads: int,
) -> Pipeline:
    """Update AD/DP by choosing between SAD and LAD"""
    cmd = [
        sys.executable,
        str(sad_lad_update),
        "--input_vcf",
        str(in_vcf),
        "--output_vcf",
        str(out_vcf),
        "--threads",
        str(threads),
    ]
    return Pipeline(Command(*cmd))


PANGENOME_META_MODULE = "sentieon_cli.pangenome_meta"

# `sentieon_cli/__init__.py` imports every pipeline, so `pangenome_meta` is
# already in `sys.modules` when `-m` re-executes it as `__main__`. The
# duplicate module is harmless -- the script holds no state -- but runpy
# warns about it on the stderr of every check job, so runpy's own warnings
# are silenced rather than left to clutter the job logs.
PANGENOME_META_WARNING_FILTER = "ignore::RuntimeWarning:runpy"


def cmd_pangenome_meta(
    subcommand: str,
    input_flag: str,
    input_file: pathlib.Path,
    reference_name: str,
    contig_prefix: str,
) -> Pipeline:
    """Run a `sentieon_cli.pangenome_meta` check on a pangenome file"""
    cmd = [
        sys.executable,
        "-W",
        PANGENOME_META_WARNING_FILTER,
        "-m",
        PANGENOME_META_MODULE,
        subcommand,
        input_flag,
        str(input_file),
        "--reference_name",
        reference_name,
        "--contig_prefix",
        contig_prefix,
    ]
    return Pipeline(Command(*cmd))


def cmd_check_pangenome_gbz(
    gbz: pathlib.Path,
    reference_name: str,
    contig_prefix: str,
) -> Pipeline:
    """Check that a sampled pangenome kept its reference paths"""
    return cmd_pangenome_meta(
        "check-gbz", "--gbz", gbz, reference_name, contig_prefix
    )


def cmd_check_pangenome_gfa(
    gfa: pathlib.Path,
    reference_name: str,
    contig_prefix: str,
) -> Pipeline:
    """Check that a pangenome GFA carries the reference's rGFA tags"""
    return cmd_pangenome_meta(
        "check-gfa", "--gfa", gfa, reference_name, contig_prefix
    )


def cmd_pyexec_indel2cnv(
    out_vcf: pathlib.Path,
    in_vcf: pathlib.Path,
    reference: pathlib.Path,
    indel2cnv_script: pathlib.Path,
    threads: int,
) -> Pipeline:
    """Convert PangenomeSV INDELs to CNV calls"""
    cmd = [
        sys.executable,
        str(indel2cnv_script),
        str(reference),
        str(in_vcf),
        str(out_vcf),
        "-t",
        str(threads),
    ]
    return Pipeline(Command(*cmd))


def cmd_pyexec_combine_cnv(
    out_vcf: pathlib.Path,
    cnv_vcf: pathlib.Path,
    converted_vcf: pathlib.Path,
    combine_script: pathlib.Path,
    *,
    preset: Optional[pathlib.Path] = None,
    sex: Optional[str] = None,
    par: Optional[pathlib.Path] = None,
    blocks: Optional[pathlib.Path] = None,
) -> Pipeline:
    """Combine CNVscope and converted SV calls.

    `preset` is the JSON file of rule overrides; without it the script
    uses its defaults. `sex` and `par`, or `blocks`, are the ploidy
    CNVscope was called with.
    """
    cmd = [
        sys.executable,
        str(combine_script),
        "--cnv",
        str(cnv_vcf),
        "--converted",
        str(converted_vcf),
    ]
    if preset:
        cmd.extend(["--preset", str(preset)])
    if sex:
        cmd.extend(["--sex", sex])
    if par:
        cmd.extend(["--par", str(par)])
    if blocks:
        cmd.extend(["--blocks", str(blocks)])
    cmd.extend(["-o", str(out_vcf)])
    return Pipeline(Command(*cmd))


def hybrid_stage1_hap(
    out_hap_bam: pathlib.Path,
    stage1_driver: BaseDriver,
    cores: int,
) -> Pipeline:
    """Sort the haplotype alignments written to stdout by HybridStage1"""
    sort_cmd = Command(
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "-o",
        str(out_hap_bam),
        # No `--sam2bam`: the algo writes unsorted BAM, not SAM, to stdout
    )
    return Pipeline(Command(*stage1_driver.build_cmd()), sort_cmd)


def hybrid_stage1(
    out_aln: pathlib.Path,
    reference: pathlib.Path,
    cores: int,
    readgroup: str,
    ins_driver: BaseDriver,
    hap_fastq_fifo: pathlib.Path,
    bwa_model: pathlib.Path,
) -> Pipeline:
    bwa_env = dict(os.environ)
    _ = bwa_env.pop("bwt_max_mem", None)

    # Send both sets of reads to bwa with cat. The HybridStage1 driver of
    # the `hybrid_stage1_hap` job writes its fastq output to the fifo, so
    # the fifo is read first to drain it while that job runs.
    fq2_cmd = Command(*ins_driver.build_cmd())
    cat_cmd = Command(
        "cat",
        str(hap_fastq_fifo),
        InputProcSub(Pipeline(fq2_cmd)),
    )

    bwa_cmd = Command(
        "sentieon",
        "bwa",
        "mem",
        "-R",
        readgroup,
        "-t",
        str(cores),
        "-x",
        str(bwa_model),
        str(reference),
        "-",
        exec_kwargs={"env": bwa_env},
    )

    sort_cmd = Command(
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "-o",
        str(out_aln),
        "--sam2bam",
    )

    return Pipeline(
        cat_cmd,
        bwa_cmd,
        sort_cmd,
    )


def hybrid_stage3(
    out_aln: pathlib.Path,
    reference: pathlib.Path,
    driver: BaseDriver,
    cores: int,
    util_sort_args: str = "",
) -> Pipeline:
    sort_cmd = Command(
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "--reference",
        str(reference),
        "-o",
        str(out_aln),
        *util_sort_args.split(),
    )
    return Pipeline(Command(*driver.build_cmd()), sort_cmd)


def bcftools_subset(
    out_vcf: pathlib.Path,
    mix_vcf: pathlib.Path,
    regions_bed: pathlib.Path,
) -> Pipeline:
    """Subset a vcf with bcftools"""
    bcftools_subset_cmd = shlex.join(
        [
            "bcftools",
            "view",
            "-T",
            "^" + str(regions_bed),
            str(mix_vcf),
        ]
    )
    vcfconvert_cmd = shlex.join(
        [
            "sentieon",
            "util",
            "vcfconvert",
            "-",
            str(out_vcf),
        ]
    )
    cp_cmd = shlex.join(
        [
            "sentieon",
            "util",
            "vcfconvert",
            str(mix_vcf),
            str(out_vcf),
        ]
    )
    shell_cmd = (
        f'if [ -s "{regions_bed}" ]; then   '  # noqa
        + bcftools_subset_cmd
        + " | "
        + vcfconvert_cmd
        + "; else   "
        + cp_cmd
        + "; fi"
    )
    return Pipeline(Command("sh", "-c", shell_cmd))


def bcftools_remove_annotations(
    out_vcf: pathlib.Path,
    in_vcf: pathlib.Path,
    annotations: List[str],
) -> Pipeline:
    """Remove annotations, such as `FORMAT/LAD`, with bcftools annotate"""
    return Pipeline(
        Command(
            "bcftools",
            "annotate",
            "-x",
            ",".join(annotations),
            "-Oz",
            "-W=tbi",
            "-o",
            str(out_vcf),
            str(in_vcf),
        )
    )


def bcftools_concat(
    out_vcf: pathlib.Path,
    in_vcfs: List[pathlib.Path],
    xargs: List[str] = ["-aD"],
) -> Pipeline:
    """VCF processing through bcftools concat"""
    concat_cmd = Command(
        "bcftools",
        "concat",
        "-W=tbi",
        "--output",
        str(out_vcf),
        *xargs,
        *[str(x) for x in in_vcfs],
    )
    return Pipeline(concat_cmd)


def filter_norm(
    out_vcf: pathlib.Path,
    in_vcf: pathlib.Path,
    reference: pathlib.Path,
) -> Pipeline:
    """Trim and normalize"""
    view_cmd = Command("bcftools", "view", "-a", "-e", 'GT="0/0"', str(in_vcf))
    norm_cmd = Command("bcftools", "norm", "-f", str(reference))
    convert_cmd = Command("sentieon", "util", "vcfconvert", "-", str(out_vcf))
    return Pipeline(view_cmd, norm_cmd, convert_cmd)


def get_rg_lines(
    input_aln: pathlib.Path,
    dry_run: bool,
) -> List[str]:
    """Read the @RG lines from an alignment file"""
    cmd = shlex.join(
        [
            "samtools",
            "view",
            "-H",
            str(input_aln),
        ]
    )
    rg_lines: List[str] = []
    if not dry_run:
        res = sp.run(cmd, shell=True, check=True, stdout=sp.PIPE)
        for line in res.stdout.decode("utf-8").split("\n"):
            if line.startswith("@RG"):
                rg_lines.append(line)
    else:
        rg_lines.append("@RG\tID:mysample-1\tSM:mysample")
    return rg_lines


def cmd_samtools_fastq_minimap2(
    out_aln: pathlib.Path,
    input_aln: pathlib.Path,
    reference: pathlib.Path,
    model_bundle: pathlib.Path,
    cores: int,
    rg_lines: List[str],
    sample_name: str,
    input_ref: Optional[pathlib.Path] = None,
    fastq_taglist: str = "*",
    minimap2_args: str = "-YL",
    util_sort_args: str = "",
    minimap2_model: Optional[Union[pathlib.Path, str]] = None,
) -> Pipeline:
    """Re-align an input BAM/CRAM/uBAM/uCRAM file with minimap2"""

    # `input_ref` decodes the input file, which may use a different
    # reference from the alignment target; it defaults to `reference`
    ref_cmd = ["--reference", str(input_ref or reference)]
    cmd_list = [
        Command(
            "samtools",
            "fastq",
            *ref_cmd,
            "-@",
            str(cores),
            "-T",
            fastq_taglist,
            str(input_aln),
        )
    ]
    mm2_model = (
        minimap2_model if minimap2_model else f"{model_bundle}/minimap2.model"
    )
    cmd_list.append(
        Command(
            "sentieon",
            "minimap2",
            "-y",
            "-t",
            str(cores),
            "-a",
            minimap2_args,
            "-x",
            str(mm2_model),
            str(reference),
            "/dev/stdin",
        )
    )

    # Commands to replace the @RG lines in the header
    for rg_line in rg_lines:
        # Add a SM value, if missing
        if "\tSM:" not in rg_line:
            rg_line += f"\tSM:{sample_name}"
        cmd_list.append(
            Command(
                "samtools",
                "addreplacerg",
                "-r",
                str(rg_line),
                "-m",
                "orphan_only",
                "-",
            )
        )
    cmd_list.append(
        Command(
            "sentieon",
            "util",
            "sort",
            "-i",
            "-",
            "-t",
            str(cores),
            "--reference",
            str(reference),
            "-o",
            str(out_aln),
            "--sam2bam",
            *util_sort_args.split(),
        )
    )
    return Pipeline(*cmd_list)


def cmd_samtools_fastq_bwa(
    out_aln: pathlib.Path,
    input_aln: pathlib.Path,
    reference: pathlib.Path,
    model_bundle: pathlib.Path,
    cores: int,
    rg_header: pathlib.Path,
    input_ref: Optional[pathlib.Path] = None,
    collate: bool = False,
    bwa_args: str = "",
    bwa_k: str = "20000000",
    fastq_taglist: str = "RG",
    util_sort_args: str = "",
    collate_prefix: Optional[pathlib.Path] = None,
) -> Pipeline:
    """Re-align an input BAM/CRAM/uBAM/uCRAM file with bwa

    With ``collate``, `samtools collate` groups the reads by name first.
    It is not run in fast mode (`-f`), which drops the reads without the
    PAIRED flag; it writes temporary files, about the size of the input,
    to ``collate_prefix``.NNNN.bam (by default, in $TMPDIR).
    """
    # `input_ref` decodes the input file, which may use a different
    # reference from the alignment target; it defaults to `reference`
    ref_cmd = ["--reference", str(input_ref or reference)]

    if collate:
        collate_cmd = Command(
            "samtools",
            "collate",
            *ref_cmd,
            "-@",
            str(cores),
            "-O",
            "-u",
            *(["-T", str(collate_prefix)] if collate_prefix else []),
            str(input_aln),
        )
        fastq_cmd = Command(
            "samtools",
            "fastq",
            "-@",
            str(cores),
            "-T",
            fastq_taglist,
            "-",
        )
    else:
        collate_cmd = None
        fastq_cmd = Command(
            "samtools",
            "fastq",
            *ref_cmd,
            "-@",
            str(cores),
            "-T",
            fastq_taglist,
            str(input_aln),
        )
    bwa_cmd = Command(
        "sentieon",
        "bwa",
        "mem",
        "-p",
        "-C",
        "-H",
        str(rg_header),
        "-t",
        str(cores),
        "-x",
        f"{model_bundle}/bwa.model",
        *bwa_args.split(),
        "-K",
        bwa_k,
        str(reference),
        "/dev/stdin",
    )
    sort_cmd = Command(
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "--reference",
        str(reference),
        "-o",
        str(out_aln),
        "--sam2bam",
        *util_sort_args.split(),
    )
    if collate_cmd:
        return Pipeline(
            collate_cmd,
            fastq_cmd,
            bwa_cmd,
            sort_cmd,
            pipe_size=ALN_PIPE_SIZE,
        )
    else:
        return Pipeline(
            fastq_cmd,
            bwa_cmd,
            sort_cmd,
            pipe_size=ALN_PIPE_SIZE,
        )


def cmd_fastq_minimap2(
    out_aln: pathlib.Path,
    fastq: pathlib.Path,
    readgroup: str,
    reference: pathlib.Path,
    model_bundle: pathlib.Path,
    cores: int,
    unzip: str = "gzip",
    minimap2_args: str = "-YL",
    util_sort_args: str = "",
) -> Pipeline:
    """Align an input fastq file with minimap2"""

    cmd1 = Command(unzip, "-dc", str(fastq))
    cmd2 = Command(
        "sentieon",
        "minimap2",
        "-t",
        str(cores),
        "-a",
        minimap2_args,
        "-x",
        f"{model_bundle}/minimap2.model",
        "-R",
        readgroup,
        str(reference),
        "/dev/stdin",
    )
    cmd3 = Command(
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "--reference",
        str(reference),
        "-o",
        str(out_aln),
        "--sam2bam",
        *util_sort_args.split(),
    )
    return Pipeline(cmd1, cmd2, cmd3)


def cmd_fastq_bwa(
    out_aln: pathlib.Path,
    r1: pathlib.Path,
    r2: Optional[pathlib.Path],
    readgroup: str,
    reference: pathlib.Path,
    model_bundle: pathlib.Path,
    cores: int,
    unzip: str = "gzip",
    bwa_args: str = "",
    bwa_k: str = "20000000",
    util_sort_args: str = "",
    numa: Optional[str] = None,
    split: Optional[str] = None,
) -> Pipeline:
    """Align an input fastq file with bwa"""
    r1_unzip = Pipeline(Command(str(unzip), "-dc", str(r1)))
    r2_unzip = None
    if r2:
        r2_unzip = Pipeline(Command(str(unzip), "-dc", str(r2)))
    bwa_cmd_args: List[Union[str, InputProcSub]] = [
        *(["taskset", "-c", numa] if numa else []),
        "sentieon",
        "bwa",
        "mem",
        "-R",
        readgroup,
        "-t",
        str(cores),
        "-x",
        f"{model_bundle}/bwa.model",
        *bwa_args.split(),
        "-K",
        bwa_k,
        *(["-p"] if (r2 and split) else []),
        str(reference),
    ]
    if split:
        extract_cmd = Pipeline(
            Command(
                "sentieon",
                "fqidx",
                "extract",
                "-F",
                str(split),
                "-K",
                bwa_k,
                InputProcSub(r1_unzip),
                *([InputProcSub(r2_unzip)] if r2_unzip else []),
            ),
        )
        bwa_cmd_args.append(InputProcSub(extract_cmd))
    else:
        bwa_cmd_args.append(InputProcSub(r1_unzip))
        if r2_unzip:
            bwa_cmd_args.append(InputProcSub(r2_unzip))
    sort_cmd = Command(
        *(["taskset", "-c", numa] if numa else []),
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-t",
        str(cores),
        "--reference",
        str(reference),
        "-o",
        str(out_aln),
        "--sam2bam",
        *util_sort_args.split(),
    )
    return Pipeline(
        Command(str(bwa_cmd_args[0]), *bwa_cmd_args[1:]),
        sort_cmd,
        pipe_size=ALN_PIPE_SIZE,
    )


def cmd_multiqc(
    input_directory: pathlib.Path,
    output_directory: pathlib.Path,
    comment: Optional[str],
) -> Pipeline:
    """Run MultiQC"""
    cmd = [
        "multiqc",
        "-o",
        str(output_directory),
    ]
    if comment:
        cmd.extend(
            [
                "-b",
                comment,
            ]
        )
    cmd.extend(
        [
            str(input_directory),
        ]
    )
    return Pipeline(Command(*cmd))


def cmd_mosdepth(
    sample_input: pathlib.Path,
    output_directory: pathlib.Path,
    fasta: Optional[pathlib.Path] = None,
    threads: int = 1,
    xargs: str = (
        "--by 500 --no-per-base --use-median -T 1,3,5,10,15,20,30,40,50"
    ),
) -> Pipeline:
    cmd = [
        "mosdepth",
        "--fasta",
        str(fasta),
        "--threads",
        str(threads),
    ]
    cmd.extend(shlex.split(xargs))
    cmd.append(str(output_directory))
    cmd.append(str(sample_input))
    return Pipeline(Command(*cmd))


# KMC fails when run with more than 128 threads
KMC_MAX_THREADS = 128

# Secondary and supplementary records. ReadWriter's flag filter takes
# `mask:v1[,v2,...]`, so this lists each nonzero value under the mask.
SECONDARY_SUPPLEMENTARY_FLAG_FILTER = "0x900:0x100,0x800,0x900"


def cmd_kmc(
    output_prefix: pathlib.Path,
    file_list: pathlib.Path,
    tmp_dir: pathlib.Path,
    k=29,
    memory=128,
    threads=1,
) -> Pipeline:
    cmd = [
        "kmc",
        f"-k{k}",
        f"-m{memory}",
        "-okff",
        f"-t{min(threads, KMC_MAX_THREADS)}",
        "-hp",
        f"@{file_list}",
        str(output_prefix),
        str(tmp_dir),
    ]
    return Pipeline(Command(*cmd))


def _readwriter_extract_cmds(
    input_aln: List[pathlib.Path],
    reference: pathlib.Path,
    extract_model: pathlib.Path,
    rw_bam: pathlib.Path,
    out_fastq: pathlib.Path,
    threads: int = 1,
    linear_bam: Optional[pathlib.Path] = None,
    qname_suffix: Optional[str] = "-PG",
    output_flag_filter: Optional[str] = "0xf00:0",
    flagged_bam: Optional[pathlib.Path] = None,
) -> Tuple[Command, Command]:
    """Read an aligned input once, writing the extracted reads to a fastq
    file and the full read stream to stdout.

    `rw_bam` must already be a symlink to /dev/stdout; ReadWriter writes to
    it, which resolves to the driver's stdout (= the pipe to pgutil
    extract). ReadWriter's ``output_flag_filter`` selects the records
    that reach pgutil extract: the default, `0xf00:0`, excludes duplicate,
    secondary, supplementary, and QC-fail records; None keeps every record.

    With ``linear_bam``, pgutil extract also writes the reads it does not
    extract to that BAM, which it sorts by coordinate. Its input must then
    be grouped by read name (see `cmd_collate_bam`).

    pgutil extract does not extract duplicate or QC-fail reads. It keeps
    the supplementary and secondary records of the reads it does not
    extract, if they are grouped with their primary record. It drops those
    of the reads it extracts, and those with no primary record in the
    input.

    With ``flagged_bam``, a second ReadWriter in the same pass writes the
    secondary and supplementary records to that BAM, in coordinate order.

    ``qname_suffix`` is added to the names of the extracted reads; None
    keeps their names.
    """
    driver = Driver(
        reference=reference,
        thread_count=threads,
        input=input_aln,
    )
    driver.add_algo(
        ReadWriter(
            rw_bam,
            bam_compression=1,
            output_flag_filter=output_flag_filter,
        )
    )
    if flagged_bam:
        driver.add_algo(
            ReadWriter(
                flagged_bam,
                bam_compression=1,
                output_flag_filter=SECONDARY_SUPPLEMENTARY_FLAG_FILTER,
            )
        )
    driver_cmd = Command(*driver.build_cmd())

    extract_cmd = Command(
        "sentieon",
        "pgutil",
        "extract",
        "-t",
        str(threads),
        "-T",
        "tp,t0",
        *(["-S", qname_suffix] if qname_suffix else []),
        "-m",
        str(extract_model),
        "-O",
        "fastq_compression=1",
        *(["-b", str(linear_bam)] if linear_bam else []),
        "-o",
        str(out_fastq),
        "-a",
        "-",
    )
    return driver_cmd, extract_cmd


def cmd_collate_bam(tmp_prefix: pathlib.Path, threads: int = 1) -> Command:
    """Group a read stream by read name, from stdin to uncompressed BAM on
    stdout.

    pgutil extract reads the grouped stream: with ungrouped input, its `-b`
    output can drop one mate of a pair. Fast mode (`-f`) is not used: it
    drops supplementary and secondary records and the reads without the
    PAIRED flag, such as the unmapped single reads of paired-end Ultima
    CRAMs. The temporary files, about the size of the input, are written
    to ``tmp_prefix``.NNNN.bam.
    """
    return Command(
        "samtools",
        "collate",
        "-u",
        "-O",
        "-@",
        str(threads),
        "-",
        str(tmp_prefix),
    )


def cmd_extract_kmc(
    output_prefix: pathlib.Path,
    out_fastq: pathlib.Path,
    input_aln: List[pathlib.Path],
    reference: pathlib.Path,
    extract_model: pathlib.Path,
    tmp_dir: pathlib.Path,
    rw_bam: pathlib.Path,
    threads: int = 1,
    linear_bam: Optional[pathlib.Path] = None,
    qname_suffix: Optional[str] = "-PG",
    collate: bool = True,
    keep_flagged: bool = False,
    flagged_bam: Optional[pathlib.Path] = None,
) -> Pipeline:
    """Extract reads from aligned input and count k-mers across all reads.

    With ``linear_bam``, pgutil extract writes the reads it does not
    extract to that BAM. With ``collate``, the reads are first grouped by
    name. Single-end reads have no mates to group.

    Without ``keep_flagged``, duplicate, secondary, supplementary, and
    QC-fail records do not reach pgutil extract or kmc. With
    ``keep_flagged``, the duplicate and QC-fail reads do, as every read in
    a fastq file does (see `_readwriter_extract_cmds`). With ``collate``
    as well, so do the secondary and supplementary records, which the
    collate groups with their primary record. Without ``collate``, they
    bypass pgutil extract: grouping single-end reads by name would cost a
    full `samtools collate` of the input. They go to ``flagged_bam`` if
    given, and are dropped otherwise; `cmd_stale_flagged_names` and
    `cmd_drop_stale_flagged` then remove those of the extracted reads.
    """
    if not keep_flagged:
        flag_filter: Optional[str] = "0xf00:0"
    elif collate:
        flag_filter = None
    else:
        flag_filter = "0x900:0"
    driver_cmd, extract_cmd = _readwriter_extract_cmds(
        input_aln,
        reference,
        extract_model,
        rw_bam,
        out_fastq,
        threads,
        linear_bam=linear_bam,
        qname_suffix=qname_suffix,
        output_flag_filter=flag_filter,
        flagged_bam=flagged_bam,
    )
    kmc_cmd = Command(
        "kmc",
        "-k29",
        "-m32",
        "-okff",
        f"-t{threads}",
        "-fa",
        "/dev/stdin",
        str(output_prefix),
        str(tmp_dir),
    )
    if collate:
        collate_cmd = cmd_collate_bam(
            tmp_dir.joinpath("extract-collate"), threads
        )
        return Pipeline(driver_cmd, collate_cmd, extract_cmd, kmc_cmd)
    return Pipeline(driver_cmd, extract_cmd, kmc_cmd)


# Names of the extracted reads that have a record in the flagged BAM: the
# first input lists the flagged BAM's read names, the second is the fastq
_STALE_FLAGGED_AWK = (
    "FILENAME == ARGV[1] { flagged[$1]; next } "
    "FNR % 4 == 1 { n = substr($1, 2); "
    "if (n in flagged) { print n; delete flagged[n] } }"
)


def cmd_stale_flagged_names(
    out_names: pathlib.Path,
    flagged_bam: pathlib.Path,
    extracted_fastq: pathlib.Path,
    unzip: str = "gzip",
) -> Pipeline:
    """List the reads of ``flagged_bam`` that pgutil extract extracted.

    Their secondary and supplementary records describe the alignment the
    realignment replaces. The extracted reads must keep their names (no
    qname suffix). Only the flagged BAM's names are held in memory.
    """
    names_cmd = Pipeline(
        Command("samtools", "view", str(flagged_bam)),
        Command("cut", "-f1"),
    )
    fastq_cmd = Pipeline(Command(unzip, "-dc", str(extracted_fastq)))
    return Pipeline(
        Command(
            "awk",
            _STALE_FLAGGED_AWK,
            InputProcSub(names_cmd),
            InputProcSub(fastq_cmd),
        ),
        file_output=out_names,
    )


def cmd_drop_stale_flagged(
    out_bam: pathlib.Path,
    flagged_bam: pathlib.Path,
    stale_names: pathlib.Path,
    threads: int = 1,
) -> Pipeline:
    """Copy ``flagged_bam`` without the records of the reads listed in
    ``stale_names``, and index the copy."""
    return Pipeline(
        Command(
            "samtools",
            "view",
            "--no-PG",
            "-@",
            str(threads),
            "-b",
            "-N",
            f"^{stale_names}",
            "--write-index",
            "-o",
            f"{out_bam}##idx##{out_bam}.bai",
            str(flagged_bam),
        )
    )


def cmd_vg_haplotypes(
    output_gbz: pathlib.Path,
    kmer_file: pathlib.Path,
    hapl: pathlib.Path,
    gbz: pathlib.Path,
    threads=1,
    verbosity=1,
    xargs: List[str] = ["--include-reference", "--diploid-sampling"],
) -> Pipeline:
    cmd = [
        "vg",
        "haplotypes",
        "-g",
        str(output_gbz),
        "-t",
        str(threads),
        "-v",
        str(verbosity),
        "-i",
        str(hapl),
        "-k",
        str(kmer_file),
        str(gbz),
    ]
    cmd.extend(xargs)
    return Pipeline(Command(*cmd))


def cmd_estimate_ploidy(
    output_json: pathlib.Path,
    aln_files: List[pathlib.Path],
    ploidy_script: pathlib.Path,
    contigs: Optional[List[str]] = None,
    autosomes: Optional[List[str]] = None,
    x_contig: Optional[str] = None,
    y_contig: Optional[str] = None,
) -> Pipeline:
    cmd = (
        [
            "python3",
            str(ploidy_script),
            "-i",
        ]
        + [str(x) for x in aln_files]
        + [
            "--outfile",
            str(output_json),
        ]
    )
    # Contig names are only supplied when they differ from the defaults
    # of the `estimate_ploidy.py` script
    if contigs:
        cmd.append("--contigs")
        cmd.extend(contigs)
    if autosomes:
        cmd.append("--autosomes")
        cmd.extend(autosomes)
    if x_contig:
        cmd.extend(["--x_contig", x_contig])
    if y_contig:
        cmd.extend(["--y_contig", y_contig])
    return Pipeline(Command(*cmd))


def cmd_t1k(
    out_prefix: pathlib.Path,
    deduped_bam: pathlib.Path,
    gene_seq: pathlib.Path,
    gene_coord: pathlib.Path,
    preset: str,
    threads=1,
) -> Pipeline:
    cmd = [
        "run-t1k",
        "--abnormalUnmapFlag",
        "-t",
        str(threads),
        "--preset",
        preset,
        "-f",
        str(gene_seq),
        "-c",
        str(gene_coord),
        "--od",
        str(out_prefix),
        "-b",
        str(deduped_bam),
    ]
    return Pipeline(Command(*cmd))


def cmd_expansion_hunter(
    out_expansions: pathlib.Path,
    input_alignments: pathlib.Path,
    reference: pathlib.Path,
    variant_catalog: pathlib.Path,
    sex="female",
    threads=1,
) -> Pipeline:
    cmd = [
        "ExpansionHunter",
        "--reads",
        str(input_alignments),
        "--reference",
        str(reference),
        "--variant-catalog",
        str(variant_catalog),
        "--sex",
        sex,
        "--threads",
        str(threads),
        "--output-prefix",
        str(out_expansions),
    ]
    return Pipeline(Command(*cmd))


def cmd_segdup_caller(
    out_segdup: pathlib.Path,
    sr_alignments: pathlib.Path,
    reference: pathlib.Path,
    sr_bundle: pathlib.Path,
    input_vcf: Optional[pathlib.Path] = None,
    sex: Optional[str] = None,
    genes: Optional[str] = None,
    overrides: Optional[List[str]] = None,
    lr_alignments: Optional[pathlib.Path] = None,
    lr_bundle: Optional[pathlib.Path] = None,
) -> Pipeline:
    """Call variants in difficult segmental duplications.

    Long reads are optional; segdup-caller needs both the long-read
    alignment and the long-read model bundle to use them.
    """
    if (lr_alignments is None) != (lr_bundle is None):
        raise ValueError(
            "segdup-caller needs both `lr_alignments` and `lr_bundle` to "
            "call with long reads"
        )

    cmd = [
        "segdup-caller",
        "--short",
        str(sr_alignments),
    ]
    if lr_alignments is not None:
        cmd.extend(["--long", str(lr_alignments)])
    cmd.extend(
        [
            "--reference",
            str(reference),
            "--sr_model",
            str(sr_bundle),
        ]
    )
    if lr_bundle is not None:
        cmd.extend(["--lr_model", str(lr_bundle)])
    if input_vcf is not None:
        cmd.extend(["--input_vcf", str(input_vcf)])
    if sex is not None:
        cmd.extend(["--sex", sex])
    if genes:
        cmd.extend(["--genes", genes])
    for override in overrides or []:
        cmd.extend(["--set", override])
    cmd.extend(["--outdir", str(out_segdup)])
    return Pipeline(Command(*cmd))


def cmd_bwa_extract(
    out_bam: pathlib.Path,
    out_fastq: pathlib.Path,
    reference: pathlib.Path,
    fastq1: List[pathlib.Path],
    fastq2: List[pathlib.Path],
    readgroup: str,
    extract_model: pathlib.Path,
    bwa_model: pathlib.Path,
    threads=1,
    unzip: str = "gzip",
    bwa_k: str = "2000000",
    numa: Optional[str] = None,
    split: Optional[str] = None,
    qname_suffix: Optional[str] = "-PG",
) -> Pipeline:
    """BWA alignment with pgutil extract

    With ``split`` ("j/n") the job aligns one share of the read pairs, read
    interleaved through `fqidx extract` with the same -K, so the batches and
    the alignments match an unsplit run; ``numa`` pins it with `taskset`.

    An empty ``fastq2`` aligns ``fastq1`` as single-end reads.
    """
    paired = bool(fastq2)
    fq_inputs = [
        InputProcSub(Pipeline(Command(unzip, "-dc", *[str(x) for x in fq])))
        for fq in ([fastq1, fastq2] if paired else [fastq1])
    ]

    pin = ["taskset", "-c", numa] if numa else []
    if split:
        reads = [
            InputProcSub(
                Pipeline(
                    Command(
                        "sentieon",
                        "fqidx",
                        "extract",
                        "-F",
                        split,
                        "-K",
                        bwa_k,
                        *fq_inputs,
                    )
                )
            )
        ]
    else:
        reads = fq_inputs

    bwa_cmd = Command(
        *pin,
        "sentieon",
        "bwa",
        "mem",
        "-R",
        readgroup,
        "-t",
        str(threads),
        "-x",
        str(bwa_model),
        "-K",
        bwa_k,
        # `fqidx extract` interleaves the read pairs
        *(["-p"] if split and paired else []),
        str(reference),
        *reads,
    )

    extract_cmd = Command(
        *pin,
        "sentieon",
        "pgutil",
        "extract",
        "-t",
        str(threads),
        *(["-S", qname_suffix] if qname_suffix else []),
        "-m",
        str(extract_model),
        "-O",
        "fastq_compression=1",
        "-b",
        str(out_bam),
        "-o",
        str(out_fastq),
    )

    return Pipeline(bwa_cmd, extract_cmd)


def cmd_vg_convert_gfa(
    output_gfa: pathlib.Path,
    input_gbz: pathlib.Path,
    reference_name: str = "GRCh38",
    threads: int = 1,
) -> Pipeline:
    """Convert GBZ to GFA"""
    cmd = [
        "vg",
        "convert",
        "-t",
        str(threads),
        "-f",
        "-Q",
        reference_name,
        str(input_gbz),
    ]
    return Pipeline(Command(*cmd), file_output=output_gfa)


def cmd_vg_paths_fasta(
    output_fasta: pathlib.Path,
    input_gbz: pathlib.Path,
) -> Pipeline:
    """Extract haplotype sequences as FASTA"""
    cmd = [
        "vg",
        "paths",
        "-x",
        str(input_gbz),
        "-H",
        "-F",
    ]
    return Pipeline(Command(*cmd), file_output=output_fasta)


def cmd_vg_gfa2fa(
    output_fasta: pathlib.Path,
    gfa_file: pathlib.Path,
) -> Pipeline:
    """Write every path of a GFA file as FASTA.

    A slower stand-in for `pgutil gfa2fa`, for driver releases whose
    `gfa2fa` handles only GRCh38 pangenomes.
    """
    cmd = ["vg", "paths", "-x", str(gfa_file), "-F"]
    return Pipeline(Command(*cmd), file_output=output_fasta)


def cmd_minimap2_lift(
    out_bam: pathlib.Path,
    sample_fasta: pathlib.Path,
    input_fastq: pathlib.Path,
    gfa_file: pathlib.Path,
    reference_fasta: pathlib.Path,
    readgroup: str,
    minimap2_model: Union[pathlib.Path, str],
    minimap2_i: str = "16G",
    threads=1,
    mm2_xargs: List[str] = [],
    lift_prefix: str = "GRCh38#0#",
    numa: Optional[str] = None,
) -> Pipeline:
    """Minimap2 alignment with pgutil lift; ``numa`` pins it with `taskset`"""
    pin = ["taskset", "-c", numa] if numa else []
    mm2_cmd = Command(
        *pin,
        "sentieon",
        "minimap2",
        "-t",
        str(threads),
        "-R",
        readgroup,
        "-a",
        "-y",
        "-I",
        minimap2_i,
        "-x",
        str(minimap2_model),
        *mm2_xargs,
        str(sample_fasta),
        str(input_fastq),
    )

    lift_cmd = Command(
        *pin,
        "sentieon",
        "pgutil",
        "lift",
        "-t",
        str(threads),
        "-F",
        str(reference_fasta) + ".fai",
        "-g",
        str(gfa_file),
        "--prefix",
        lift_prefix,
    )

    sort_cmd = Command(
        *pin,
        "sentieon",
        "util",
        "sort",
        "-i",
        "-",
        "-r",
        str(reference_fasta),
        "-t",
        str(threads),
        "-o",
        str(out_bam),
    )

    return Pipeline(mm2_cmd, lift_cmd, sort_cmd)


def cmd_samtools_faidx_regions(
    out_fasta: pathlib.Path,
    reference: pathlib.Path,
    regions_file: pathlib.Path,
) -> Pipeline:
    """Extract the contigs listed in `regions_file`"""
    return Pipeline(
        Command(
            "samtools",
            "faidx",
            str(reference),
            "-r",
            str(regions_file),
            "-o",
            str(out_fasta),
        )
    )


def cmd_minimap2_index(
    out_index: pathlib.Path,
    fasta: pathlib.Path,
    preset: str,
    threads: int = 1,
) -> Pipeline:
    """Build a minimap2 index"""
    return Pipeline(
        Command(
            "sentieon",
            "minimap2",
            "-x",
            preset,
            "-t",
            str(threads),
            "-d",
            str(out_index),
            str(fasta),
        )
    )


def cmd_hapslice_minimap2(
    out_bam: pathlib.Path,
    script: pathlib.Path,
    haplotypes: pathlib.Path,
    index: pathlib.Path,
    sample: str,
    threads: int = 1,
    entry: str = "hapslice",
) -> Pipeline:
    """Align the haplotype slices to the reference"""
    driver = Driver(passthru=True)
    driver.add_algo(
        LuaScript(script, [haplotypes, "-"], entry=entry),
    )
    mm2_cmd = Command(
        "sentieon",
        "minimap2",
        "-a",
        "-x",
        "asm5",
        "-O17,81",
        "-E3,1",
        "--secondary=no",
        "-t",
        str(threads),
        "-R",
        f"@RG\\tID:{sample}\\tSM:{sample}",
        str(index),
        "-",
    )
    sort_cmd = Command(
        "sentieon",
        "util",
        "sort",
        "-t",
        str(threads),
        "-i",
        "-",
        "--sam2bam",
        "-o",
        str(out_bam),
    )
    return Pipeline(Command(*driver.build_cmd()), mm2_cmd, sort_cmd)


def _aln_fasta_procsubs(
    aln: List[Tuple[pathlib.Path, pathlib.Path]],
    threads: int = 1,
) -> List[InputProcSub]:
    """FASTA process substitutions for `(alignment, decode reference)`
    pairs"""
    procsubs: List[InputProcSub] = []
    for aln_file, decode_ref in aln:
        procsubs.append(
            InputProcSub(
                Pipeline(
                    Command(
                        "samtools",
                        "fasta",
                        "--reference",
                        str(decode_ref),
                        "-@",
                        str(threads),
                        str(aln_file),
                    )
                )
            )
        )
    return procsubs


def _kmc_stdin_cmd(
    output_prefix: pathlib.Path,
    tmp_dir: pathlib.Path,
    k: int = 29,
    memory: int = 30,
    threads: int = 1,
) -> Command:
    """The patched KMC reading a FASTA stream from stdin"""
    return Command(
        "kmc",
        f"-k{k}",
        f"-m{memory}",
        "-okff",
        f"-t{min(threads, KMC_MAX_THREADS)}",
        "-fa",
        "/dev/stdin",
        str(output_prefix),
        str(tmp_dir),
    )


def cmd_hybrid_kmc(
    output_prefix: pathlib.Path,
    fastq: List[pathlib.Path],
    aln: List[Tuple[pathlib.Path, pathlib.Path]],
    tmp_dir: pathlib.Path,
    k: int = 29,
    memory: int = 30,
    threads: int = 1,
    unzip: str = "gzip",
) -> Pipeline:
    """Count k-mers across fastq and aligned reads.

    KMC accepts a single input format per run, so the fastq files are
    converted to FASTA and the aligned reads are extracted with
    `samtools fasta`, and one FASTA stream is fed to the patched KMC
    through stdin. Each alignment is supplied as an
    `(alignment, decode reference)` pair.
    """
    cat_args: List[Union[str, InputProcSub]] = []
    if fastq:
        fq_fasta = Pipeline(
            Command(
                unzip,
                "-dc",
                *[str(x) for x in fastq],
            ),
            Command("awk", 'NR%4==1{print ">"substr($0,2)} NR%4==2{print}'),
        )
        cat_args.append(InputProcSub(fq_fasta))
    cat_args.extend(_aln_fasta_procsubs(aln, threads))
    cat_cmd = Command("cat", *cat_args)
    kmc_cmd = _kmc_stdin_cmd(output_prefix, tmp_dir, k, memory, threads)
    return Pipeline(cat_cmd, kmc_cmd)


def cmd_hybrid_extract_kmc(
    output_prefix: pathlib.Path,
    out_fastq: pathlib.Path,
    sr_aln: List[pathlib.Path],
    lr_aln: List[Tuple[pathlib.Path, pathlib.Path]],
    reference: pathlib.Path,
    extract_model: pathlib.Path,
    tmp_dir: pathlib.Path,
    rw_bam: pathlib.Path,
    k: int = 29,
    memory: int = 30,
    threads: int = 1,
) -> Pipeline:
    """Extract reads from aligned short-read input and count k-mers across
    the short and long reads in a single pass.

    The aligned short reads are read once: `pgutil extract` writes the
    extracted reads to `out_fastq` and passes the full read stream on to
    KMC. Each long-read alignment is supplied as an
    `(alignment, decode reference)` pair.
    """
    driver_cmd, extract_cmd = _readwriter_extract_cmds(
        sr_aln,
        reference,
        extract_model,
        rw_bam,
        out_fastq,
        threads,
    )
    cat_args: List[Union[str, InputProcSub]] = [
        InputProcSub(Pipeline(driver_cmd, extract_cmd))
    ]
    cat_args.extend(_aln_fasta_procsubs(lr_aln, threads))
    cat_cmd = Command("cat", *cat_args)
    kmc_cmd = _kmc_stdin_cmd(output_prefix, tmp_dir, k, memory, threads)
    return Pipeline(cat_cmd, kmc_cmd)


# Extract graph update regions from the phase sets of LongReadSV calls.
LONGREAD_SV_BED_AWK = """!/^#/ {
    n=split($10,a,":");
    ps=a[n];
    if (ps != "." && ps ~ /^chr[^_]+_[0-9]+_[0-9]+$/) {
        split(ps,b,"_");
        print b[1], b[2], b[3];
    }
}"""


def cmd_longread_sv_bed(
    out_bed: pathlib.Path,
    sv_vcf: pathlib.Path,
    ref_fai: pathlib.Path,
) -> Pipeline:
    """Generate a BED file of graph update regions from LongReadSV calls"""
    zcat_cmd = Command("zcat", str(sv_vcf))
    awk_cmd = Command("awk", "-F\t", LONGREAD_SV_BED_AWK, "OFS=\t")
    sort_cmd = Command("bedtools", "sort", "-faidx", str(ref_fai), "-i", "-")
    merge_cmd = Command("bedtools", "merge")
    return Pipeline(
        zcat_cmd,
        awk_cmd,
        sort_cmd,
        merge_cmd,
        file_output=out_bed,
    )


def cmd_pgutil_gfa2fa(
    out_fasta: pathlib.Path,
    ref_fai: pathlib.Path,
    gfa_file: pathlib.Path,
    prefix: Optional[str] = None,
) -> Pipeline:
    """Generate FASTA sequences from a pangenome graph

    ``prefix`` is the graph's reference contig prefix, for graphs whose
    prefix is not `gfa2fa`'s default, GRCh38#0#. `--prefix` was added in
    driver release 202503.05, and earlier releases reject it.
    """
    prefix_args = ["--prefix", prefix] if prefix else []
    cmd = Command(
        "sentieon",
        "pgutil",
        "gfa2fa",
        "-F",
        str(ref_fai),
        "-g",
        str(gfa_file),
        *prefix_args,
        "-o",
        str(out_fasta),
    )
    return Pipeline(cmd)


def cmd_samtools_faidx(
    fasta: pathlib.Path,
) -> Pipeline:
    """Index a FASTA file"""
    return Pipeline(Command("samtools", "faidx", str(fasta)))


# An awk program that drops every `##contig` header line except the one
# for the `contig` variable, whether its ID comes first or not
KEEP_CONTIG_AWK = (
    "/^##contig=/ { "
    'if (index($0, "<ID=" contig ",") || index($0, "<ID=" contig ">") '
    '|| index($0, ",ID=" contig ",") || index($0, ",ID=" contig ">")) '
    "print; next } 1"
)


def cmd_bcftools_merge_trim(
    shard_vcf: pathlib.Path,
    raw_vcf: pathlib.Path,
    pop_vcf: pathlib.Path,
    trim_script: pathlib.Path,
    subset_bed: pathlib.Path,
    contig: str,
    merge_rules: str,
    merge_xargs: List[str] = [],
    view_xargs: List[str] = [],
):
    """Merge and trim the variants of one shard, on `contig`

    `bcftools merge` sets QUAL to the highest QUAL of the merged records
    and, under its default `--filter-logic +`, combines their FILTERs. The
    population VCF's QUAL is cleared before the merge (the merge ignores
    a missing QUAL), so the output keeps the input VCF's, and FILTER is
    cleared from both inputs. Each input is restricted to `subset_bed` as
    it is read, since `-R` cannot be combined with `--no-index`.

    `--no-index` refuses inputs whose headers list different contigs, or
    the same contigs in a different order, as the input VCF (the
    reference's contigs) and a population VCF generally do. Both inputs
    keep only the `##contig` line of the shard's contig, so the shard VCF
    lists that contig alone; concatenating the shards in reference order
    lists the contigs in that order again.
    """

    def subset(vcf: pathlib.Path, remove: str) -> Pipeline:
        return Pipeline(
            Command(
                "bcftools",
                "annotate",
                "--no-version",
                "--regions-file",
                str(subset_bed),
                "--regions-overlap",
                "pos",
                "-x",
                remove,
                str(vcf),
            ),
            Command("awk", "-v", f"contig={contig}", KEEP_CONTIG_AWK),
        )

    merge_cmd = Command(
        "bcftools",
        "merge",
        "--no-index",
        *merge_xargs,
        "-i",
        merge_rules,
        InputProcSub(subset(raw_vcf, "FILTER")),
        InputProcSub(subset(pop_vcf, "QUAL,FILTER")),
    )

    trim_cmd = Command(
        "python3",
        str(trim_script),
    )

    view_cmd = Command(
        "bcftools",
        "view",
        *view_xargs,
        "-W=tbi",
        "-o",
        str(shard_vcf),
    )

    return Pipeline(merge_cmd, trim_cmd, view_cmd)


def cmd_bcftools_subset_remove(
    out_vcf: pathlib.Path,
    in_vcf: pathlib.Path,
    regions_file: pathlib.Path,
    remove: str,
) -> Pipeline:
    """Restrict a VCF to `regions_file` and remove the `remove`
    annotations, such as `FILTER`"""
    return Pipeline(
        Command(
            "bcftools",
            "annotate",
            "--no-version",
            "--regions-file",
            str(regions_file),
            "-x",
            remove,
            "-W=tbi",
            "-O",
            "z",
            "-o",
            str(out_vcf),
            str(in_vcf),
        )
    )
