"""The single-CRAM flow of dnascope-pangenome, selected by a model bundle
with `bundleVersion` 2.0 or later"""

import json
import os
import pathlib
import sys
from unittest.mock import patch

import packaging.version
import pytest

sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
)

import test_sentieon_pangenome  # noqa: E402

from sentieon_cli import command_strings as cmds  # noqa: E402
from sentieon_cli.sentieon_pangenome import (  # noqa: E402
    SENT_PANGENOME_MIN_VERSIONS,
)
from tests.utils.test_helpers import write_bundle  # noqa: E402

TWO_NODES = ["0-95", "96-191"]
LANES = ["0-47", "48-95", "96-143", "144-191"]
LEFT_ALIGN = "IndelLeftAlignReadTransform,rgid=rg1-mm2"


class SingleCramBase:
    # Use the pangenome tests' fixtures without inheriting, and so
    # re-running, their tests
    def setup_method(self):
        self.base = test_sentieon_pangenome.TestSentieonPangenome()
        self.base.setup_method()
        self.tmp = self.base.mock_dir
        self.out_aln = self.tmp / "output_deduped.cram"

    def bam_pipeline(self, **overrides):
        pipeline = self.base.create_pipeline()
        pipeline.single_cram = True
        for key, value in overrides.items():
            setattr(pipeline, key, value)
        return pipeline

    def fastq_pipeline(self, **overrides):
        pipeline = self.base.create_fastq_pipeline()
        pipeline.single_cram = True
        for key, value in overrides.items():
            setattr(pipeline, key, value)
        return pipeline

    @staticmethod
    def all_jobs(dag):
        return list(dag.waiting_jobs) + list(dag.ready_jobs)

    def job(self, dag, name):
        return next(j for j in self.all_jobs(dag) if j.name == name)

    def names(self, dag):
        return [j.name for j in self.all_jobs(dag)]

    @staticmethod
    def deps(dag, job):
        return {d.name for d in dag.waiting_jobs.get(job, set())}


class TestBundleDetection(SingleCramBase):
    MEMBERS = [
        "dnascope.model",
        "extract.model",
        "minimap2.model",
        "cnv.model",
    ]

    def validate(self, bundle_version=None):
        bundle_info = {
            "minScriptVersion": "1.0.0",
            "pipeline": "Sentieon pangenome",
            "platform": "Illumina",
            "SentieonVcfID": "population",
        }
        if bundle_version is not None:
            bundle_info["bundleVersion"] = bundle_version
        write_bundle(
            self.base.mock_bundle,
            {
                "bundle_info.json": json.dumps(bundle_info).encode(),
                **{name: b"" for name in self.MEMBERS},
            },
        )
        pipeline = self.base.create_pipeline()
        pipeline.validate_bundle()
        return pipeline

    @pytest.mark.parametrize("version", ["2.0", "2.1", "2.10", "3.0"])
    def test_bundle_version_2_selects_the_single_cram_flow(self, version):
        assert self.validate(version).single_cram

    @pytest.mark.parametrize("version", [None, "1.4", "1.5", "1.99"])
    def test_older_bundles_keep_the_flow(self, version):
        assert not self.validate(version).single_cram

    def test_invalid_bundle_version(self):
        with pytest.raises(SystemExit):
            self.validate("two")

    def test_default_flow_is_unchanged(self):
        dag = self.base.create_pipeline().build_dag()
        shells = " ".join(str(j.shell) for j in self.all_jobs(dag))
        for arg in ("samtools collate", "sample-linear.bam", "_deduped."):
            assert arg not in shells.replace("_mm2_deduped.", "")
        assert "LR:1" in str(self.job(dag, "mm2-lift").shell)
        assert "sad-lad-update" in self.names(dag)
        assert " -S -PG " in str(self.job(dag, "extract-kmc").shell)

    def test_default_flow_fastq_keeps_the_read_name_suffix(self):
        dag = self.base.create_fastq_pipeline().build_dag()
        assert " -S -PG " in str(self.job(dag, "bwa-extract").shell)


class TestBamInput(SingleCramBase):
    def test_extract_reads_collated_bam(self):
        pipeline = self.bam_pipeline()
        dag = pipeline.build_dag()
        cmd = str(self.job(dag, "extract-kmc").shell)
        rw, collate, extract, kmc = cmd.split(" | ")
        assert "--algo ReadWriter" in rw
        # Every record reaches pgutil extract, grouped with its read
        assert "--output_flag_filter" not in rw
        assert collate == (
            f"samtools collate -u -O -@ {pipeline.cores} - "
            f"{self.tmp}/extract-collate"
        )
        assert extract.startswith("sentieon pgutil extract")
        # pgutil sorts the linear BAM, so no `bam_need_sort=0`
        assert (
            "-O fastq_compression=1 "
            f"-b {self.tmp}/sample-linear.bam "
            f"-o {self.tmp}/sample-bwa.fq.gz -a -" in extract
        )
        assert "bam_need_sort" not in extract
        # The extracted reads keep their names
        assert " -S " not in extract and "-PG" not in extract
        assert kmc.startswith("kmc ")

    @pytest.mark.parametrize(
        "tech", ["Ultima", "ULTIMA", "Axelios", "AXELIOS"]
    )
    def test_single_end_reads_are_not_collated(self, tech):
        """Single-end reads skip the collate, which costs a pass over the
        whole input: the secondary and supplementary records, which would
        need it, bypass pgutil extract, and the duplicate and QC-fail
        reads reach it"""
        pipeline = self.bam_pipeline(tech=tech)
        dag = pipeline.build_dag()
        cmd = str(self.job(dag, "extract-kmc").shell)
        rw, extract, kmc = cmd.split(" | ")
        assert (
            f"--output_flag_filter 0x900:0 {self.tmp}/extract-kmc-rw.bam "
            "--algo ReadWriter --bam_compression 1 "
            "--output_flag_filter 0x900:0x100,0x800,0x900 "
            f"{self.tmp}/sample-flagged.bam"
        ) in rw
        assert rw.endswith(f"{self.tmp}/sample-flagged.bam")
        assert "samtools collate" not in cmd
        assert extract.startswith("sentieon pgutil extract")
        assert f"-b {self.tmp}/sample-linear.bam" in extract
        assert " -S " not in extract

    @pytest.mark.parametrize("tech", ["Ultima", "AXELIOS"])
    def test_single_end_drops_stale_flagged_records(self, tech):
        """The secondary and supplementary records of the extracted reads
        are dropped, alongside vg haplotypes"""
        dag = self.bam_pipeline(tech=tech).build_dag()
        stale = self.job(dag, "flagged-stale-names")
        drop = self.job(dag, "flagged-drop-stale")
        assert self.deps(dag, stale) == {"extract-kmc"}
        assert self.deps(dag, drop) == {"flagged-stale-names"}
        assert stale.threads == 0 and drop.threads == 0
        stale_cmd = str(stale.shell)
        assert stale_cmd.startswith("awk ")
        assert f"samtools view {self.tmp}/sample-flagged.bam | cut -f1" in (
            stale_cmd
        )
        assert f"-dc {self.tmp}/sample-bwa.fq.gz" in stale_cmd
        assert stale_cmd.endswith(f">'{self.tmp}/sample-flagged-stale.txt'")
        drop_cmd = str(drop.shell)
        assert f"-N '^{self.tmp}/sample-flagged-stale.txt'" in drop_cmd
        assert drop_cmd.endswith(f"{self.tmp}/sample-flagged.bam")
        assert f"{self.tmp}/sample-flagged-kept.bam##idx##" in drop_cmd

    @pytest.mark.parametrize("tech", ["Ultima", "AXELIOS"])
    def test_single_end_calling_reads_the_kept_flagged_records(self, tech):
        dag = self.bam_pipeline(tech=tech).build_dag()
        name = "dnascope" if tech == "AXELIOS" else "readwriter"
        job = self.job(dag, name)
        cmd = str(job.shell)
        for bam in (
            "sample-linear.bam",
            "sample-flagged-kept.bam",
            "sample-mm2.bam",
        ):
            assert f"--input {self.tmp}/{bam}" in cmd
        assert cmd.count("--input ") == 3
        assert f"--input {self.tmp}/sample-flagged.bam" not in cmd
        assert "flagged-drop-stale" in self.deps(dag, job)

    def test_paired_end_has_no_flagged_bam(self):
        dag = self.bam_pipeline().build_dag()
        names = self.names(dag)
        assert "flagged-stale-names" not in names
        assert "flagged-drop-stale" not in names
        assert "sample-flagged" not in str(self.job(dag, "extract-kmc").shell)

    @pytest.mark.parametrize("tech", ["Illumina", "Element", "UltimaPE"])
    def test_paired_end_reads_are_collated(self, tech):
        dag = self.bam_pipeline(tech=tech).build_dag()
        cmd = str(self.job(dag, "extract-kmc").shell)
        assert "samtools collate -u -O " in cmd
        assert "--output_flag_filter" not in cmd

    @pytest.mark.parametrize(
        "tech,collated",
        [("Illumina", False), ("UltimaPE", True), ("Ultima", False)],
    )
    def test_default_flow_filters_flagged_reads(self, tech, collated):
        """The two-CRAM flow drops the flagged reads ahead of pgutil
        extract; UltimaPE reads are grouped by name, without fast mode,
        which drops the reads without the PAIRED flag"""
        pipeline = self.base.create_pipeline()
        pipeline.tech = tech
        cmd = str(self.job(pipeline.build_dag(), "extract-kmc").shell)
        assert "--output_flag_filter 0xf00:0" in cmd
        assert ("samtools collate -u -O " in cmd) == collated
        assert "collate -f" not in cmd

    def test_axelios_has_no_read_filter(self):
        """AXELIOS data needs no UltimaReadFilter, so ReadWriter rides
        along with the calling pass"""
        dag = self.bam_pipeline(tech="AXELIOS").build_dag()
        call = str(self.job(dag, "dnascope").shell)
        assert "UltimaReadFilter" not in call
        assert f"--read_filter {LEFT_ALIGN} " in call
        assert f"--algo ReadWriter {self.out_aln}" in call
        assert "readwriter" not in self.names(dag)

    def test_single_minimap2_pass(self):
        dag = self.bam_pipeline().build_dag()
        names = self.names(dag)
        assert [n for n in names if n.startswith("mm2")] == ["mm2-lift"]
        cmd = str(self.job(dag, "mm2-lift").shell)
        assert "/minimap2.model" in cmd
        assert " -d " not in cmd and " -q " not in cmd
        # The lifted alignment is an intermediate file
        assert f"-o {self.tmp}/sample-mm2.bam" in cmd
        assert "_mm2_deduped" not in cmd

    def test_lifted_reads_have_lr_2(self):
        dag = self.bam_pipeline().build_dag()
        cmd = str(self.job(dag, "mm2-lift").shell)
        assert "ID:rg1-mm2" in cmd and "LR:2" in cmd and "LR:1" not in cmd

    def test_calling_reads_the_linear_and_lifted_alignments(self):
        dag = self.bam_pipeline().build_dag()
        job = self.job(dag, "dnascope")
        cmd = str(job.shell)
        for bam in ("sample-linear.bam", "sample-mm2.bam"):
            assert f"--input {self.tmp}/{bam}" in cmd
        assert cmd.count("--input ") == 2
        assert f"--input {self.base.mock_bam}" not in cmd
        assert f"--read_filter {LEFT_ALIGN}" in cmd
        assert "mm2-lift" in self.deps(dag, job)

    def test_readwriter_rides_along_with_calling(self):
        dag = self.bam_pipeline().build_dag()
        cmd = str(self.job(dag, "dnascope").shell)
        assert f"--algo ReadWriter {self.out_aln}" in cmd
        # after the callers
        assert cmd.index("--algo DNAscope") < cmd.index("--algo ReadWriter")
        assert "readwriter" not in self.names(dag)

    def test_no_duplicate_marking(self):
        names = self.names(self.bam_pipeline().build_dag())
        assert not [n for n in names if "dedup" in n or "locuscollector" in n]

    def test_sex_aware_callers_read_the_input(self):
        pipeline = self.bam_pipeline()
        pipeline.build_dag()
        assert pipeline.sr_alignments == [self.base.mock_bam]

    def readwriter_job(self, dag):
        job = self.job(dag, "readwriter")
        cmd = str(job.shell)
        assert f"--algo ReadWriter {self.out_aln}" in cmd
        for bam in ("sample-linear.bam", "sample-mm2.bam"):
            assert f"--input {self.tmp}/{bam}" in cmd
        assert f"--read_filter {LEFT_ALIGN}" in cmd
        assert "--interval" not in cmd
        assert {"extract-kmc", "mm2-lift"} <= self.deps(dag, job)
        return job

    def test_bed_writes_the_alignments_separately(self):
        """The calling pass reads only the BED intervals; the alignment
        output keeps every read"""
        dag = self.bam_pipeline(bed=self.base.mock_ref).build_dag()
        self.readwriter_job(dag)
        cmd = str(self.job(dag, "dnascope").shell)
        assert "--interval" in cmd and "ReadWriter" not in cmd
        assert f"--read_filter {LEFT_ALIGN}" in cmd

    def test_ultima_writes_the_alignments_separately(self):
        """The UltimaReadFilter is for calling only"""
        dag = self.bam_pipeline(tech="Ultima").build_dag()
        cmd = str(self.readwriter_job(dag).shell)
        assert "UltimaReadFilter" not in cmd
        call = str(self.job(dag, "dnascope").shell)
        assert "--read_filter UltimaReadFilter" in call
        assert f"--read_filter {LEFT_ALIGN}" in call
        assert "ReadWriter" not in call

    def test_skip_small_variants_still_writes_the_alignments(self):
        dag = self.bam_pipeline(skip_small_variants=True).build_dag()
        self.readwriter_job(dag)
        assert "dnascope" not in self.names(dag)

    def test_sv_only_calling_carries_the_readwriter(self):
        dag = self.bam_pipeline(
            skip_small_variants=True, call_svs=True
        ).build_dag()
        cmd = str(self.job(dag, "dnascope").shell)
        assert "--algo PangenomeSV" in cmd
        assert f"--algo ReadWriter {self.out_aln}" in cmd
        assert "readwriter" not in self.names(dag)

    def test_no_depth_update(self):
        pipeline = self.bam_pipeline()
        dag = pipeline.build_dag()
        assert "sad-lad-update" not in self.names(dag)
        apply_cmd = str(self.job(dag, "model-apply").shell)
        assert str(pipeline.output_vcf) in apply_cmd
        assert "sample-snv_apply" not in apply_cmd

    def test_gvcf_without_depth_update(self):
        pipeline = self.bam_pipeline(gvcf=True)
        dag = pipeline.build_dag()
        assert "sad-lad-update" not in self.names(dag)
        out_gvcf = str(pipeline.output_vcf).replace(".vcf.gz", ".g.vcf.gz")
        assert out_gvcf in str(self.job(dag, "model-apply").shell)
        gvcftyper = self.job(dag, "gvcftyper")
        assert self.deps(dag, gvcftyper) == {"model-apply"}

    def test_bam_format(self):
        dag = self.bam_pipeline(bam_format=True).build_dag()
        cmd = str(self.job(dag, "dnascope").shell)
        assert f"--algo ReadWriter {self.tmp}/output_deduped.bam" in cmd


class TestFastqInput(SingleCramBase):
    def test_one_dedup_over_both_alignments(self):
        dag = self.fastq_pipeline().build_dag()
        names = self.names(dag)
        assert "dedup-bwa" not in names and "dedup-mm2" not in names
        for name in ("locuscollector", "dedup"):
            cmd = str(self.job(dag, name).shell)
            for bam in ("sample-bwa.bam", "sample-mm2.bam"):
                assert f"--input {self.tmp}/{bam}" in cmd
            assert cmd.count("--input ") == 2
            assert f"--read_filter {LEFT_ALIGN}" in cmd
        dedup = self.job(dag, "dedup")
        cmd = str(dedup.shell)
        assert "--algo Dedup" in cmd and str(self.out_aln) in cmd
        assert "output_metrics/output.txt.dedup_metrics.txt" in cmd
        lc = self.job(dag, "locuscollector")
        assert {"bwa-extract", "mm2-lift"} <= self.deps(dag, lc)

    def test_single_minimap2_pass_with_lr_2(self):
        dag = self.fastq_pipeline().build_dag()
        assert [n for n in self.names(dag) if n.startswith("mm2")] == [
            "mm2-lift"
        ]
        cmd = str(self.job(dag, "mm2-lift").shell)
        assert "ID:rg1-mm2" in cmd and "LR:2" in cmd

    def test_bwa_extract_is_unchanged(self):
        dag = self.fastq_pipeline().build_dag()
        cmd = str(self.job(dag, "bwa-extract").shell)
        assert f"-b {self.tmp}/sample-bwa.bam" in cmd
        assert "samtools collate" not in cmd
        # The extracted reads keep their names
        assert " -S " not in cmd and "-PG" not in cmd

    def test_calling_reads_the_output(self):
        dag = self.fastq_pipeline().build_dag()
        job = self.job(dag, "dnascope")
        cmd = str(job.shell)
        assert f"--input {self.out_aln}" in cmd
        assert cmd.count("--input ") == 1
        assert "ReadWriter" not in cmd and "IndelLeftAlign" not in cmd
        assert "dedup" in self.deps(dag, job)

    def test_downstream_reads_the_output(self):
        pipeline = self.fastq_pipeline()
        dag = pipeline.build_dag()
        assert pipeline.sr_alignments == [self.out_aln]
        assert str(self.out_aln) in str(self.job(dag, "metrics").shell)

    def test_no_depth_update(self):
        dag = self.fastq_pipeline().build_dag()
        assert "sad-lad-update" not in self.names(dag)


class TestNumaLanes(SingleCramBase):
    def lane_dag(self):
        pipeline = self.fastq_pipeline(cores=192)
        with patch(
            "sentieon_cli.util.find_numa_nodes", return_value=TWO_NODES
        ):
            pipeline.configure()
        assert pipeline.numa_nodes == LANES
        return pipeline.build_dag()

    def test_dedup_reads_every_lane(self):
        dag = self.lane_dag()
        cmd = str(self.job(dag, "locuscollector").shell)
        for j in range(4):
            for stem in ("sample-bwa", "sample-mm2"):
                assert f"--input {self.tmp}/{stem}-{j}.bam" in cmd
        assert cmd.count("--input ") == 8
        assert {f"mm2-lift-{j}" for j in range(4)} <= self.deps(
            dag, self.job(dag, "locuscollector")
        )


class TestSingleEndFastq(SingleCramBase):
    """Fastq input without `--r2_fastq`"""

    def single_end_pipeline(self, **overrides):
        return self.fastq_pipeline(r2_fastq=[], tech="AXELIOS", **overrides)

    def test_jobs_match_paired_end(self):
        paired = self.names(self.fastq_pipeline().build_dag())
        assert self.names(self.single_end_pipeline().build_dag()) == paired

    def test_bwa_extract_reads_r1_only(self):
        pipeline = self.single_end_pipeline()
        cmd = str(self.job(pipeline.build_dag(), "bwa-extract").shell)
        assert cmd.count("-dc ") == 1
        assert f"-dc {pipeline.r1_fastq[0]})' | sentieon pgutil" in cmd
        assert " -p " not in cmd
        # The extracted reads keep their names
        assert " -S " not in cmd and "-PG" not in cmd

    def test_one_dedup_over_both_alignments(self):
        dag = self.single_end_pipeline().build_dag()
        cmd = str(self.job(dag, "dedup").shell)
        for bam in ("sample-bwa.bam", "sample-mm2.bam"):
            assert f"--input {self.tmp}/{bam}" in cmd
        assert str(self.out_aln) in cmd

    def test_numa_lanes(self):
        pipeline = self.single_end_pipeline(cores=192)
        with patch(
            "sentieon_cli.util.find_numa_nodes", return_value=TWO_NODES
        ):
            pipeline.configure()
        assert pipeline.numa_nodes == LANES
        dag = pipeline.build_dag()
        for j in range(4):
            cmd = str(self.job(dag, f"bwa-extract-{j}").shell)
            assert f"fqidx extract -F {j}/4 -K 10000000 " in cmd
            assert cmd.count("-dc ") == 1
            assert " -p " not in cmd
            assert self.deps(dag, self.job(dag, f"mm2-lift-{j}")) >= {
                f"bwa-extract-{j}"
            }


class TestCommandStrings:
    @pytest.mark.parametrize(
        "split, numa, expected",
        [
            (
                None,
                None,
                "sentieon bwa mem -R '@RG\\tID:rg1\\tSM:s1' -t 8 "
                "-x bwa.model -K 10000000 ref.fa "
                "'<(gzip -dc r1a.fq.gz r1b.fq.gz)' | "
                "sentieon pgutil extract -t 8 -m extract.model "
                "-O fastq_compression=1 -b bwa.bam -o ext.fq.gz",
            ),
            (
                "1/2",
                "48-95",
                "taskset -c 48-95 sentieon bwa mem -R '@RG\\tID:rg1\\tSM:s1' "
                "-t 8 -x bwa.model -K 10000000 ref.fa "
                "'<(sentieon fqidx extract -F 1/2 -K 10000000 "
                "'\"'\"'<(gzip -dc r1a.fq.gz r1b.fq.gz)'\"'\"')' | "
                "taskset -c 48-95 sentieon pgutil extract -t 8 "
                "-m extract.model -O fastq_compression=1 -b bwa.bam "
                "-o ext.fq.gz",
            ),
        ],
    )
    def test_bwa_extract_single_end(self, split, numa, expected):
        cmd = str(
            cmds.cmd_bwa_extract(
                pathlib.Path("bwa.bam"),
                pathlib.Path("ext.fq.gz"),
                pathlib.Path("ref.fa"),
                [pathlib.Path("r1a.fq.gz"), pathlib.Path("r1b.fq.gz")],
                [],
                "@RG\\tID:rg1\\tSM:s1",
                pathlib.Path("extract.model"),
                pathlib.Path("bwa.model"),
                threads=8,
                bwa_k="10000000",
                numa=numa,
                split=split,
                qname_suffix=None,
            )
        )
        assert cmd == expected

    @pytest.mark.parametrize("linear_bam", [None, "linear.bam"])
    def test_extract_kmc_linear_bam(self, linear_bam):
        cmd = str(
            cmds.cmd_extract_kmc(
                pathlib.Path("kmers"),
                pathlib.Path("ext.fq.gz"),
                [pathlib.Path("in.cram")],
                pathlib.Path("ref.fa"),
                pathlib.Path("extract.model"),
                pathlib.Path("tmp"),
                pathlib.Path("rw.bam"),
                threads=8,
                linear_bam=pathlib.Path(linear_bam) if linear_bam else None,
            )
        )
        assert (
            " | samtools collate -u -O -@ 8 - "
            "tmp/extract-collate | sentieon pgutil extract " in cmd
        )
        if linear_bam:
            assert "-b linear.bam -o ext.fq.gz -a -" in cmd
        else:
            assert " -b " not in cmd
        assert " -S -PG " in cmd

    def test_extract_kmc_without_collate_or_suffix(self):
        cmd = str(
            cmds.cmd_extract_kmc(
                pathlib.Path("kmers"),
                pathlib.Path("ext.fq.gz"),
                [pathlib.Path("in.cram")],
                pathlib.Path("ref.fa"),
                pathlib.Path("extract.model"),
                pathlib.Path("tmp"),
                pathlib.Path("rw.bam"),
                threads=8,
                linear_bam=pathlib.Path("linear.bam"),
                qname_suffix=None,
                collate=False,
            )
        )
        assert "samtools collate" not in cmd
        assert (
            "rw.bam | sentieon pgutil extract -t 8 -T tp,t0 -m extract.model "
            "-O fastq_compression=1 -b linear.bam -o ext.fq.gz -a - | kmc "
        ) in cmd

    @pytest.mark.parametrize(
        "collate,rw_end",
        [
            (
                True,
                "rw.bam | samtools collate -u -O -@ 8 - tmp/extract-collate",
            ),
            (False, "--output_flag_filter 0x900:0 rw.bam"),
        ],
    )
    def test_extract_kmc_keep_flagged(self, collate, rw_end):
        cmd = str(
            cmds.cmd_extract_kmc(
                pathlib.Path("kmers"),
                pathlib.Path("ext.fq.gz"),
                [pathlib.Path("in.cram")],
                pathlib.Path("ref.fa"),
                pathlib.Path("extract.model"),
                pathlib.Path("tmp"),
                pathlib.Path("rw.bam"),
                threads=8,
                linear_bam=pathlib.Path("linear.bam"),
                qname_suffix=None,
                collate=collate,
                keep_flagged=True,
            )
        )
        assert f"{rw_end} | sentieon pgutil extract " in cmd
        assert ("--output_flag_filter" in cmd) != collate
        assert ("samtools collate" in cmd) == collate

    def test_extract_kmc_flagged_bam(self):
        cmd = str(
            cmds.cmd_extract_kmc(
                pathlib.Path("kmers"),
                pathlib.Path("ext.fq.gz"),
                [pathlib.Path("in.cram")],
                pathlib.Path("ref.fa"),
                pathlib.Path("extract.model"),
                pathlib.Path("tmp"),
                pathlib.Path("rw.bam"),
                threads=8,
                linear_bam=pathlib.Path("linear.bam"),
                qname_suffix=None,
                collate=False,
                keep_flagged=True,
                flagged_bam=pathlib.Path("flagged.bam"),
            )
        )
        assert (
            "--algo ReadWriter --bam_compression 1 "
            "--output_flag_filter 0x900:0 rw.bam "
            "--algo ReadWriter --bam_compression 1 "
            "--output_flag_filter 0x900:0x100,0x800,0x900 flagged.bam "
            "| sentieon pgutil extract "
        ) in cmd

    def test_stale_flagged_names(self):
        cmd = str(
            cmds.cmd_stale_flagged_names(
                pathlib.Path("stale.txt"),
                pathlib.Path("flagged.bam"),
                pathlib.Path("ext.fq.gz"),
                unzip="igzip",
            )
        )
        assert cmd == (
            "awk 'FILENAME == ARGV[1] { flagged[$1]; next } "
            "FNR % 4 == 1 { n = substr($1, 2); "
            "if (n in flagged) { print n; delete flagged[n] } }' "
            "'<(samtools view flagged.bam | cut -f1)' "
            "'<(igzip -dc ext.fq.gz)' >'stale.txt'"
        )

    def test_samtools_supports_negated_qname_file(self):
        """`samtools view -N ^FILE` needs samtools 1.19"""
        assert SENT_PANGENOME_MIN_VERSIONS["samtools"] >= (
            packaging.version.Version("1.19")
        )

    def test_drop_stale_flagged(self):
        cmd = str(
            cmds.cmd_drop_stale_flagged(
                pathlib.Path("kept.bam"),
                pathlib.Path("flagged.bam"),
                pathlib.Path("stale.txt"),
            )
        )
        assert cmd == (
            "samtools view --no-PG -@ 1 -b -N '^stale.txt' --write-index "
            "-o 'kept.bam##idx##kept.bam.bai' flagged.bam"
        )

    @pytest.mark.parametrize("suffix", ["-PG", None])
    def test_bwa_extract_suffix(self, suffix):
        cmd = str(
            cmds.cmd_bwa_extract(
                pathlib.Path("bwa.bam"),
                pathlib.Path("ext.fq.gz"),
                pathlib.Path("ref.fa"),
                [pathlib.Path("r1.fq.gz")],
                [pathlib.Path("r2.fq.gz")],
                "@RG\\tID:rg1\\tSM:s1",
                pathlib.Path("extract.model"),
                pathlib.Path("bwa.model"),
                threads=8,
                qname_suffix=suffix,
            )
        )
        flags = "-S -PG " if suffix else ""
        assert f"sentieon pgutil extract -t 8 {flags}-m extract.model" in cmd
