"""
The hap-length table: homopolymer run lengths on the sample's haplotypes
"""

from dataclasses import dataclass
import pathlib
import re
from typing import Dict, Iterable, List

from .. import command_strings as cmds
from ..dag import DAG
from ..driver import LuaScript
from ..job import Job
from .base import Stage, StageResult, driver_job

# Contigs excluded from the primary-contig index
NON_PRIMARY_CONTIG = re.compile(r"_alt$|^HLA-|_decoy$|^chrEBV$")

# Contigs of the hap-length table
HAPLEN_CONTIG = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$")


def primary_contigs(fai_data: Dict[str, Dict[str, int]]) -> List[str]:
    """Primary contigs of the reference"""
    return [c for c in fai_data if not NON_PRIMARY_CONTIG.search(c)]


def haplen_intervals(fai_data: Dict[str, Dict[str, int]]) -> List[str]:
    """BED lines for the hap-length table"""
    return [
        f"{c}\t0\t{v['length']}\n"
        for c, v in fai_data.items()
        if HAPLEN_CONTIG.match(c)
    ]


@dataclass(kw_only=True)
class PrimaryIndexResult(StageResult):
    """The jobs and the index of `PrimaryIndexStage`"""

    index: pathlib.Path


@dataclass(kw_only=True)
class PrimaryIndexStage(Stage):
    """minimap2 index of the reference's primary contigs"""

    fai_data: Dict[str, Dict[str, int]]
    prefix: pathlib.Path

    def add_to(
        self, dag: DAG, upstream: Iterable[Job] = ()
    ) -> PrimaryIndexResult:
        deps = set(upstream)
        contigs = pathlib.Path(str(self.prefix) + ".contigs")
        fasta = pathlib.Path(str(self.prefix) + ".fa")
        index = pathlib.Path(str(self.prefix) + ".asm5.mmi")
        if not self.ctx.dry_run:
            contigs.write_text(
                "".join(f"{c}\n" for c in primary_contigs(self.fai_data))
            )

        fasta_job = Job(
            cmds.cmd_samtools_faidx_regions(
                fasta, self.ctx.reference, contigs
            ),
            "primary-fasta",
            0,
            task_name="hap-table",
        )
        index_job = Job(
            cmds.cmd_minimap2_index(
                index, fasta, "asm5", threads=self.ctx.cores
            ),
            "primary-index",
            0,
            task_name="hap-table",
        )
        dag.add_job(fasta_job, deps)
        dag.add_job(index_job, {fasta_job})
        return PrimaryIndexResult(
            jobs=[fasta_job, index_job],
            terminal={index_job},
            index=index,
        )


@dataclass(kw_only=True)
class HapTableResult(StageResult):
    """The jobs and the table of `HapTableStage`"""

    table: pathlib.Path


@dataclass(kw_only=True)
class HapTableStage(Stage):
    """Hap-length table from the sample's haplotypes"""

    script: pathlib.Path
    haplotypes: pathlib.Path
    index: pathlib.Path
    sample: str
    fai_data: Dict[str, Dict[str, int]]
    haps_bam: pathlib.Path
    table: pathlib.Path
    slice_entry: str = "hapslice"
    table_entry: str = "haplen"

    def add_to(self, dag: DAG, upstream: Iterable[Job] = ()) -> HapTableResult:
        deps = set(upstream)
        bed = pathlib.Path(str(self.table).removesuffix(".tsv.gz") + ".bed")
        if not self.ctx.dry_run:
            bed.write_text("".join(haplen_intervals(self.fai_data)))

        haps_job = Job(
            cmds.cmd_hapslice_minimap2(
                self.haps_bam,
                self.script,
                self.haplotypes,
                self.index,
                self.sample,
                threads=self.ctx.cores,
                entry=self.slice_entry,
            ),
            "haps-bam",
            self.ctx.cores,
            task_name="hap-table",
        )
        haplen_job = driver_job(
            self.ctx,
            [
                LuaScript(
                    self.script, [self.table], entry=self.table_entry
                )
            ],
            name="haplen",
            task_name="hap-table",
            inputs=[self.haps_bam],
            interval=bed,
        )
        dag.add_job(haps_job, deps)
        dag.add_job(haplen_job, {haps_job})
        return HapTableResult(
            jobs=[haps_job, haplen_job],
            terminal={haplen_job},
            table=self.table,
        )
