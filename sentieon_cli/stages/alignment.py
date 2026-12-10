"""
Read alignment and read extraction

Alignment jobs are the roots of every pipeline DAG: they read the run's
input files and depend on nothing. Because a few pipelines need the jobs
before they insert them, these stages split the work in two -- ``build``
constructs the jobs, ``add_to`` inserts what ``build`` returned.
"""

from abc import abstractmethod
from dataclasses import dataclass, field
import itertools
import logging
import pathlib
import shutil
from typing import Iterable, List, Optional, Tuple, Union

import packaging.version

from .. import command_strings as cmds
from ..dag import DAG
from ..driver import ReadWriter
from ..job import Job
from .base import Stage, StageResult, driver_job

BWA_REALIGN_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202308"),
    "samtools": packaging.version.Version("1.16"),
}

BWA_FASTQ_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202308"),
}

MINIMAP2_REALIGN_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202308"),
    "samtools": packaging.version.Version("1.16"),
}

MINIMAP2_FASTQ_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202308"),
}


def aln_suffix(bam_format: bool) -> str:
    """The file extension for an aligned output file"""
    return "bam" if bam_format else "cram"


def find_unzip(logger: logging.Logger) -> str:
    """The decompression tool to read gzipped fastq with.

    ``igzip`` is considerably faster but is not always installed, so fall
    back to ``gzip``.
    """
    unzip = "igzip"
    if not shutil.which(unzip):
        logger.warning(
            "igzip is recommended for decompression, but is not "
            "available. Falling back to gzip.",
        )
        unzip = "gzip"
    return unzip


@dataclass(kw_only=True)
class AlignResult(StageResult):
    """The jobs and outputs of an `AlignmentStage`.

    * ``outputs`` -- the aligned files, in input order.
    * ``cleanup_paths`` -- files a later ``rm`` job should delete once the
      alignment has been consumed; empty when the stage writes only
      final outputs.
    """

    outputs: List[pathlib.Path]
    cleanup_paths: List[pathlib.Path]


@dataclass(kw_only=True)
class AlignmentStage(Stage):
    """A group of alignment jobs, all of them DAG roots.

    Subclasses implement :meth:`build`, which constructs the jobs and
    inserts nothing. :meth:`add_to` then adds each of them with the same
    dependencies, since no alignment job depends on another.
    """

    @abstractmethod
    def build(self) -> AlignResult:
        """Construct this stage's jobs without touching a DAG"""

    def add_to(self, dag: DAG, upstream: Iterable[Job] = ()) -> AlignResult:
        deps = set(upstream)
        result = self.build()
        for job in result.jobs:
            dag.add_job(job, deps)
        return result


@dataclass(kw_only=True)
class BwaRealignStage(AlignmentStage):
    """Re-align BAM/CRAM/uBAM/uCRAM input to the reference with bwa.

    The @RG lines of each input are read at build time and written to a
    header file in the run's temporary directory, which the alignment
    command passes to `samtools fastq`.

    When duplicate marking follows, the alignment is an intermediate: it
    is written to the temporary directory as a lightly compressed BAM
    instead of to the output directory.
    """

    inputs: List[pathlib.Path]
    model_bundle: pathlib.Path
    bam_format: bool = False
    duplicate_marking: str = "markdup"
    input_ref: Optional[pathlib.Path] = None
    collate: bool = False
    bwa_args: str = ""
    bwa_k: str = "20000000"
    util_sort_args: str = ""

    def build(self) -> AlignResult:
        suffix = aln_suffix(self.bam_format)
        util_sort_args = self.util_sort_args
        dedup_follows = self.duplicate_marking != "none"
        if dedup_follows:
            suffix = "bam"
            util_sort_args += " --bam_compression 1 "

        jobs: List[Job] = []
        outputs: List[pathlib.Path] = []
        cleanup_paths: List[pathlib.Path] = []
        for i, input_aln in enumerate(self.inputs):
            out_aln = pathlib.Path(
                str(self.ctx.output_vcf).replace(
                    ".vcf.gz", f"_bwa_sorted_{i}.{suffix}"
                )
            )
            if dedup_follows:
                out_aln = self.ctx.tmp_dir.joinpath(f"bwa_sorted_{i}.{suffix}")
            rg_lines = cmds.get_rg_lines(input_aln, self.ctx.dry_run)
            rg_header = self.ctx.tmp_dir.joinpath(f"input_{i}.hdr")
            with open(rg_header, "w", encoding="utf-8") as rg_fh:
                for line in rg_lines:
                    print(line, file=rg_fh)
            jobs.append(
                Job(
                    cmds.cmd_samtools_fastq_bwa(
                        out_aln,
                        input_aln,
                        self.ctx.reference,
                        self.model_bundle,
                        self.ctx.cores,
                        rg_header,
                        self.input_ref,
                        collate=self.collate,
                        bwa_args=self.bwa_args,
                        bwa_k=self.bwa_k,
                        util_sort_args=util_sort_args,
                        collate_prefix=self.ctx.tmp_dir.joinpath(
                            f"bam-align-collate-{i}"
                        ),
                    ),
                    f"bam-align-{i}",
                    self.ctx.cores,
                    task_name="alignment",
                )
            )
            outputs.append(out_aln)
            if dedup_follows:
                cleanup_paths.append(out_aln)
                cleanup_paths.append(pathlib.Path(str(out_aln) + ".bai"))

        return AlignResult(
            jobs=jobs,
            terminal=set(jobs),
            outputs=outputs,
            cleanup_paths=cleanup_paths,
        )


@dataclass(kw_only=True)
class BwaFastqStage(AlignmentStage):
    """Align short-read fastq pairs to the reference with bwa.

    With more than one NUMA node the reads of each pair are split across
    the nodes: one job per (fastq pair, node), each pinned with `taskset`
    and taking a share of the cores and a node token, so the scheduler
    runs exactly one alignment per node.
    """

    r1_fastq: List[pathlib.Path]
    r2_fastq: List[pathlib.Path]
    readgroups: List[str]
    model_bundle: pathlib.Path
    numa_nodes: List[str] = field(default_factory=list)
    bam_format: bool = False
    duplicate_marking: str = "markdup"
    unzip: str = "gzip"
    bwa_args: str = ""
    bwa_k: str = "20000000"
    util_sort_args: str = ""

    def build(self) -> AlignResult:
        n_alignment_jobs = max(1, len(self.numa_nodes))
        split_alignment = len(self.numa_nodes) > 1
        suffix = aln_suffix(self.bam_format)
        util_sort_args = self.util_sort_args
        dedup_follows = self.duplicate_marking != "none"
        if dedup_follows:
            suffix = "bam"
            util_sort_args += " --bam_compression 1 "

        jobs: List[Job] = []
        outputs: List[pathlib.Path] = []
        cleanup_paths: List[pathlib.Path] = []
        for i, (r1, r2, rg) in enumerate(
            itertools.zip_longest(
                self.r1_fastq, self.r2_fastq, self.readgroups
            )
        ):
            for j in range(n_alignment_jobs):
                out_aln = pathlib.Path(
                    str(self.ctx.output_vcf).replace(
                        ".vcf.gz", f"_bwa_sorted_fq_{i}_{j}.{suffix}"
                    )
                )
                if dedup_follows:
                    out_aln = self.ctx.tmp_dir.joinpath(
                        f"bwa_sorted_fq_{i}_{j}.{suffix}"
                    )
                numa = self.numa_nodes[j] if split_alignment else None
                split = f"{j}/{n_alignment_jobs}" if split_alignment else None
                split_cores = max(1, int(self.ctx.cores / n_alignment_jobs))
                jobs.append(
                    Job(
                        cmds.cmd_fastq_bwa(
                            out_aln,
                            r1,
                            r2,
                            rg,
                            self.ctx.reference,
                            self.model_bundle,
                            split_cores,
                            self.unzip,
                            self.bwa_args,
                            self.bwa_k,
                            util_sort_args,
                            numa,
                            split,
                        ),
                        f"bam-align-{i}-{j}",
                        split_cores,
                        resources={f"node{j}": 1},
                        task_name="alignment",
                    )
                )
                outputs.append(out_aln)
                if dedup_follows:
                    cleanup_paths.append(out_aln)
                    cleanup_paths.append(pathlib.Path(str(out_aln) + ".bai"))

        return AlignResult(
            jobs=jobs,
            terminal=set(jobs),
            outputs=outputs,
            cleanup_paths=cleanup_paths,
        )


@dataclass(kw_only=True)
class Minimap2RealignStage(AlignmentStage):
    """Re-align long-read BAM/CRAM/uBAM/uCRAM input with minimap2.

    ``minimap2_model`` overrides the model the aligner picks up from the
    bundle; the pangenome pipelines use it to select the long-read model.
    """

    inputs: List[pathlib.Path]
    model_bundle: pathlib.Path
    sample_name: str
    bam_format: bool = False
    input_ref: Optional[pathlib.Path] = None
    fastq_taglist: str = "*"
    minimap2_args: str = "-YL"
    util_sort_args: str = ""
    minimap2_model: Optional[Union[pathlib.Path, str]] = None

    def build(self) -> AlignResult:
        suffix = aln_suffix(self.bam_format)
        jobs: List[Job] = []
        outputs: List[pathlib.Path] = []
        for i, input_aln in enumerate(self.inputs):
            out_aln = pathlib.Path(
                str(self.ctx.output_vcf).replace(
                    ".vcf.gz", f"_mm2_sorted_{i}.{suffix}"
                )
            )
            rg_lines = cmds.get_rg_lines(input_aln, self.ctx.dry_run)
            jobs.append(
                Job(
                    cmds.cmd_samtools_fastq_minimap2(
                        out_aln,
                        input_aln,
                        self.ctx.reference,
                        self.model_bundle,
                        self.ctx.cores,
                        rg_lines,
                        self.sample_name,
                        self.input_ref,
                        self.fastq_taglist,
                        self.minimap2_args,
                        self.util_sort_args,
                        self.minimap2_model,
                    ),
                    f"bam-realign-{i}",
                    self.ctx.cores,
                    task_name="alignment",
                )
            )
            outputs.append(out_aln)

        return AlignResult(
            jobs=jobs,
            terminal=set(jobs),
            outputs=outputs,
            cleanup_paths=[],
        )


@dataclass(kw_only=True)
class Minimap2FastqStage(AlignmentStage):
    """Align long-read fastq to the reference with minimap2"""

    fastq: List[pathlib.Path]
    readgroups: List[str]
    model_bundle: pathlib.Path
    bam_format: bool = False
    unzip: str = "gzip"
    minimap2_args: str = "-YL"
    util_sort_args: str = ""

    def build(self) -> AlignResult:
        suffix = aln_suffix(self.bam_format)
        jobs: List[Job] = []
        outputs: List[pathlib.Path] = []
        for i, (fq, rg) in enumerate(zip(self.fastq, self.readgroups)):
            out_aln = pathlib.Path(
                str(self.ctx.output_vcf).replace(
                    ".vcf.gz", f"_mm2_sorted_fq_{i}.{suffix}"
                )
            )
            jobs.append(
                Job(
                    cmds.cmd_fastq_minimap2(
                        out_aln,
                        fq,
                        rg,
                        self.ctx.reference,
                        self.model_bundle,
                        self.ctx.cores,
                        self.unzip,
                        self.minimap2_args,
                        self.util_sort_args,
                    ),
                    f"align-{i}",
                    self.ctx.cores,
                    task_name="alignment",
                )
            )
            outputs.append(out_aln)

        return AlignResult(
            jobs=jobs,
            terminal=set(jobs),
            outputs=outputs,
            cleanup_paths=[],
        )


# `sentieon fqidx extract` rejects -K below 10,000,000, so a split run needs
# at least this. dnascope-pangenome uses it whether or not it splits: each
# lane then forms the batches an unsplit run would, and results match
# across machines
PANGENOME_BWA_K = "10000000"


def lane_path(path: pathlib.Path, lane: int) -> pathlib.Path:
    """`sample-bwa.fq.gz` -> `sample-bwa-<lane>.fq.gz`"""
    stem, _, ext = path.name.partition(".")
    return path.with_name(f"{stem}-{lane}.{ext}" if ext else f"{stem}-{lane}")


@dataclass(kw_only=True)
class BwaExtractStage(AlignmentStage):
    """Align short-read fastq with bwa and extract the reads a pangenome
    pipeline needs, in a single pass.

    ``readgroup`` is the rendered `@RG` string; the pangenome pipelines
    derive it differently from the input readgroup. An empty ``r2_fastq``
    aligns ``r1_fastq`` as single-end reads.
    """

    output_bam: pathlib.Path
    output_fastq: pathlib.Path
    r1_fastq: List[pathlib.Path]
    r2_fastq: List[pathlib.Path]
    readgroup: str
    extract_model: pathlib.Path
    bwa_model: pathlib.Path
    unzip: str = "gzip"
    name: str = "bwa-extract"
    task_name: str = "alignment"
    numa_nodes: List[str] = field(default_factory=list)
    # None keeps cmd_bwa_extract's default, or PANGENOME_BWA_K when split
    bwa_k: Optional[str] = None
    # Suffix for the extracted reads' names; None keeps their names
    qname_suffix: Optional[str] = "-PG"

    def lane_paths(self) -> List[Tuple[pathlib.Path, pathlib.Path]]:
        """(bam, fastq) per lane: one lane per NUMA node when there are
        several, else the single output pair"""
        if len(self.numa_nodes) <= 1:
            return [(self.output_bam, self.output_fastq)]
        return [
            (lane_path(self.output_bam, j), lane_path(self.output_fastq, j))
            for j in range(len(self.numa_nodes))
        ]

    def build(self) -> AlignResult:
        lanes = self.lane_paths()
        n = len(lanes)
        cores = max(1, int(self.ctx.cores / n))
        bwa_k = self.bwa_k or (PANGENOME_BWA_K if n > 1 else None)
        jobs: List[Job] = []
        for j, (bam, fastq) in enumerate(lanes):
            jobs.append(
                Job(
                    cmds.cmd_bwa_extract(
                        bam,
                        fastq,
                        self.ctx.reference,
                        self.r1_fastq,
                        self.r2_fastq,
                        self.readgroup,
                        self.extract_model,
                        self.bwa_model,
                        cores,
                        unzip=self.unzip,
                        **({"bwa_k": bwa_k} if bwa_k else {}),
                        numa=self.numa_nodes[j] if n > 1 else None,
                        split=f"{j}/{n}" if n > 1 else None,
                        qname_suffix=self.qname_suffix,
                    ),
                    f"{self.name}-{j}" if n > 1 else self.name,
                    cores,
                    resources={f"node{j}": 1} if n > 1 else None,
                    task_name=self.task_name,
                )
            )
        return AlignResult(
            jobs=jobs,
            terminal=set(jobs),
            outputs=[x for lane in lanes for x in lane],
            cleanup_paths=[],
        )


@dataclass(kw_only=True)
class ReadWriterStage(AlignmentStage):
    """Rewrite alignments with `sentieon driver --algo ReadWriter`.

    With several inputs the driver merges them; with an ``interval`` it
    extracts the reads overlapping that region.
    """

    inputs: List[pathlib.Path]
    output: pathlib.Path
    name: str
    task_name: str
    threads: Optional[int] = None
    interval: Optional[Union[pathlib.Path, str]] = None

    def build(self) -> AlignResult:
        job = driver_job(
            self.ctx,
            [ReadWriter(self.output)],
            inputs=self.inputs,
            interval=self.interval,
            name=self.name,
            task_name=self.task_name,
            threads=self.threads,
        )
        return AlignResult(
            jobs=[job],
            terminal={job},
            outputs=[self.output],
            cleanup_paths=[],
        )
