"""
Unit tests for SentieonPangenome pipeline logic
"""

import pathlib
import pytest
import tempfile
import sys
import os
import json
from unittest.mock import patch, MagicMock

# Add the parent directory to the path to import sentieon_cli
sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
)

from sentieon_cli.base_pangenome import BasePangenome
from sentieon_cli.sentieon_pangenome import SentieonPangenome
from sentieon_cli.util import SampleSex
from sentieon_cli.dag import DAG
from tests.utils.test_helpers import write_bundle


class TestSentieonPangenome:
    """Test Sentieon pangenome pipeline logic"""

    def setup_method(self):
        """Setup test fixtures"""
        self.temp_dir = tempfile.mkdtemp()
        self.mock_dir = pathlib.Path(self.temp_dir)

        # Create mock files
        self.mock_vcf = self.mock_dir / "output.vcf.gz"
        self.mock_ref = self.mock_dir / "reference.fa"
        self.mock_bam = self.mock_dir / "sample.bam"
        self.mock_bundle = self.mock_dir / "model.bundle"
        self.mock_gbz = self.mock_dir / "pangenome.grch38.gbz"
        self.mock_hapl = self.mock_dir / "pangenome.grch38.hapl"
        self.mock_pop_vcf = self.mock_dir / "population.vcf.gz"

        # Create empty files
        for file_path in [
            self.mock_ref,
            self.mock_bam,
            self.mock_bundle,
            self.mock_gbz,
            self.mock_hapl,
            self.mock_pop_vcf,
        ]:
            file_path.touch()

        # Create reference index
        with open(str(self.mock_ref) + ".fai", "w") as f:
            f.write("chr1\t1000\t0\t80\t81\n")

    def create_pipeline(self):
        """Create a SentieonPangenome pipeline for testing"""
        pipeline = SentieonPangenome()

        # Setup mocks
        pipeline.logger = MagicMock()

        # Configure arguments
        pipeline.output_vcf = self.mock_vcf
        pipeline.reference = self.mock_ref
        pipeline.model_bundle = self.mock_bundle
        pipeline.sample_input = [self.mock_bam]
        pipeline.gbz = self.mock_gbz
        pipeline.hapl = self.mock_hapl
        pipeline.pop_vcf = self.mock_pop_vcf
        pipeline.cores = 2
        pipeline.dry_run = True
        pipeline.skip_version_check = True
        pipeline.skip_contig_checks = True
        pipeline.skip_pangenome_name_checks = True
        pipeline.skip_pop_vcf_id_check = True
        pipeline.tmp_dir = self.mock_dir

        # The pangenome reference, normally resolved by validate()
        pipeline.pangenome_ref_name = "GRCh38"
        pipeline.pangenome_contig_prefix = "GRCh38#0#"

        # Mock parsing fai
        pipeline.fai_data = {"chr1": {"length": 1000}}
        pipeline.shards = [MagicMock()]
        pipeline.shards[0].contig = "chr1"
        pipeline.shards[0].start = 1
        pipeline.shards[0].stop = 1000

        # Mock pop vcf contigs
        pipeline.pop_vcf_contigs = {"chr1": 1000}

        # Mock collection readgroups
        pipeline.bam_readgroups = [{"ID": "rg1", "SM": "sample1"}]
        pipeline.fastq_readgroup = {}
        pipeline.tech = "Illumina"
        pipeline.has_cnv_model = True
        pipeline.pcr_free = False

        return pipeline

    def create_fastq_pipeline(self):
        """Create a fastq-input SentieonPangenome pipeline for testing.

        The default fixture uses BAM/CRAM input, which does not exercise the
        dedup/metrics branch of ``build_dag``. This variant provides
        FASTQ input so the bwa/mm2 dedup jobs are created.
        """
        mock_r1 = self.mock_dir / "sample_R1.fastq.gz"
        mock_r2 = self.mock_dir / "sample_R2.fastq.gz"
        for fq in (mock_r1, mock_r2):
            fq.touch()

        pipeline = self.create_pipeline()
        pipeline.sample_input = []
        pipeline.r1_fastq = [mock_r1]
        pipeline.r2_fastq = [mock_r2]
        pipeline.fastq_readgroup = {"ID": "rg1", "SM": "sample1"}
        pipeline.skip_metrics = False
        pipeline.skip_multiqc = True
        return pipeline

    def test_dedup_metrics_output(self):
        """Dedup on the primary (bwa) alignment emits a --metrics file that
        lands in the metrics directory scanned by MultiQC."""
        pipeline = self.create_fastq_pipeline()
        dag = pipeline.build_dag()

        job_names, all_jobs = self._get_all_job_names(dag)
        assert "dedup-bwa" in job_names
        assert "dedup-mm2" in job_names

        bwa_dedup = next(j for j in all_jobs if j.name == "dedup-bwa")
        bwa_cmd = str(bwa_dedup.shell)
        assert "--algo Dedup" in bwa_cmd
        assert "--metrics" in bwa_cmd
        assert "output_metrics/output.txt.dedup_metrics.txt" in bwa_cmd

        # The mm2 dedup does not emit a duplicate-metrics file
        mm2_dedup = next(j for j in all_jobs if j.name == "dedup-mm2")
        assert "--metrics" not in str(mm2_dedup.shell)

    @pytest.mark.parametrize("cores,kmc_threads", [(2, 2), (256, 128)])
    def test_kmc_threads(self, cores, kmc_threads):
        """KMC runs with the pipeline's cores, capped at 128 threads"""
        pipeline = self.create_fastq_pipeline()
        pipeline.cores = cores
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        kmc_job = next(j for j in all_jobs if j.name == "kmc")
        assert f" -t{kmc_threads} " in str(kmc_job.shell)

    def test_metrics_input_bwa_only(self):
        """The metrics job reads only the bwa alignment; including the mm2
        alignment would count the extracted reads it re-aligns twice."""
        pipeline = self.create_fastq_pipeline()
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        metrics_job = next(j for j in all_jobs if j.name == "metrics")
        metrics_cmd = str(metrics_job.shell)
        assert "output_bwa_deduped.cram" in metrics_cmd
        assert "output_mm2_deduped.cram" not in metrics_cmd

    def test_dedup_metrics_skipped(self):
        """No Dedup --metrics output when metrics collection is skipped."""
        pipeline = self.create_fastq_pipeline()
        pipeline.skip_metrics = True
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        bwa_dedup = next(j for j in all_jobs if j.name == "dedup-bwa")
        assert "--metrics" not in str(bwa_dedup.shell)

    def test_model_apply_default(self):
        """Model apply runs by default and writes the
        intermediate, not the final output VCF."""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()

        # Verify DAG is created
        assert isinstance(dag, DAG)

        # Check for model-apply job
        job_names = [job.name for job in dag.waiting_jobs.keys()]
        assert "model-apply" in job_names

        apply_job = next(
            j for j in dag.waiting_jobs if j.name == "model-apply"
        )
        cmd_str = str(apply_job.shell)
        assert str(self.snv_apply_vcf(pipeline)) in cmd_str
        # The final output is written by the AD-update job
        assert str(pipeline.output_vcf) not in cmd_str

    def test_skip_model_apply(self):
        """Test that model apply job is skipped when requested"""
        pipeline = self.create_pipeline()
        pipeline.skip_model_apply = True
        dag = pipeline.build_dag()

        # Verify DAG is created
        assert isinstance(dag, DAG)

        # Neither the model apply nor the AD update runs
        job_names, _ = self._get_all_job_names(dag)
        assert "model-apply" not in job_names
        assert "sad-lad-update" not in job_names

        # The concat job of the transfer writes the final output
        concat_job = next(
            j for j in dag.waiting_jobs if j.name == "merge-trim-concat"
        )
        args_str = " ".join(
            [str(arg) for arg in concat_job.shell.nodes[0].args]
        )
        assert str(pipeline.output_vcf) in args_str
        assert str(self.snv_apply_vcf(pipeline)) not in args_str

    def test_skip_model_apply_gvcf(self):
        """With --skip_model_apply and --gvcf, the transfer writes the
        final gVCF, and GVCFtyper reads it"""
        pipeline = self.create_pipeline()
        pipeline.skip_model_apply = True
        pipeline.gvcf = True
        dag = pipeline.build_dag()

        job_names, all_jobs = self._get_all_job_names(dag)
        assert "model-apply" not in job_names
        assert "sad-lad-update" not in job_names

        expected_gvcf = str(pipeline.output_vcf).replace(
            ".vcf.gz", ".g.vcf.gz"
        )
        concat_job = next(j for j in all_jobs if j.name == "merge-trim-concat")
        concat_cmd = str(concat_job.shell)
        assert expected_gvcf in concat_cmd
        assert str(self.snv_apply_vcf(pipeline)) not in concat_cmd

        gvcftyper_job = next(j for j in all_jobs if j.name == "gvcftyper")
        assert expected_gvcf in str(gvcftyper_job.shell)
        assert dag.waiting_jobs[gvcftyper_job] == {concat_job}

    def test_gq_bands_override(self):
        """--gq_bands reaches DNAscope"""
        pipeline = self.create_pipeline()
        pipeline.gvcf = True
        pipeline.gq_bands = "1-60/5,99"
        dag = pipeline.build_dag()
        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job = next(j for j in all_jobs if j.name == "dnascope")
        assert "--gq_bands 1-60/5,99" in str(job.shell)

    def test_gq_bands_only_with_gvcf(self):
        """Without --gvcf, DNAscope gets no --gq_bands"""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()
        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job = next(j for j in all_jobs if j.name == "dnascope")
        assert "--gq_bands" not in str(job.shell)

    def test_gvcf_adds_gvcftyper_and_routes_outputs(self):
        """--gvcf produces a .g.vcf.gz from model-apply,
        updates it into the final .g.vcf.gz, then runs GVCFtyper on the
        updated gVCF to produce the final VCF at output_vcf."""
        pipeline = self.create_pipeline()
        pipeline.gvcf = True
        dag = pipeline.build_dag()

        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job_names = [job.name for job in all_jobs]
        assert "model-apply" in job_names
        assert "sad-lad-update" in job_names
        assert "gvcftyper" in job_names

        expected_gvcf = str(pipeline.output_vcf).replace(
            ".vcf.gz", ".g.vcf.gz"
        )
        apply_gvcf = str(self.snv_apply_vcf(pipeline))
        assert apply_gvcf.endswith("sample-snv_apply.g.vcf.gz")

        # DNAscope emits gVCF; model-apply writes gVCF
        for name in ("dnascope", "model-apply"):
            job = next(j for j in all_jobs if j.name == name)
            cmd_str = str(job.shell)
            if name == "dnascope":
                assert "--emit_mode gvcf" in cmd_str
                assert "--gq_bands 10-60/10" in cmd_str
            else:
                assert apply_gvcf in cmd_str
                assert expected_gvcf not in cmd_str

        # The update job rewrites it to the final .g.vcf.gz
        apply_job = next(j for j in all_jobs if j.name == "model-apply")
        ad_update_job = next(j for j in all_jobs if j.name == "sad-lad-update")
        update_cmd = str(ad_update_job.shell)
        assert f"--input_vcf {apply_gvcf}" in update_cmd
        assert f"--output_vcf {expected_gvcf}" in update_cmd
        assert dag.waiting_jobs[ad_update_job] == {apply_job}

        # GVCFtyper reads the updated gVCF and writes the final VCF
        gvcftyper_job = next(j for j in all_jobs if j.name == "gvcftyper")
        cmd_str = str(gvcftyper_job.shell)
        assert "--algo GVCFtyper" in cmd_str
        assert expected_gvcf in cmd_str
        assert apply_gvcf not in cmd_str
        assert str(pipeline.output_vcf) in cmd_str
        assert dag.waiting_jobs[gvcftyper_job] == {ad_update_job}
        assert "--dbsnp" not in cmd_str

    def test_gvcftyper_annotates_dbsnp(self):
        pipeline = self.create_pipeline()
        pipeline.gvcf = True
        pipeline.dbsnp = pathlib.Path(self.temp_dir) / "dbsnp.vcf.gz"
        dag = pipeline.build_dag()

        gvcftyper_job = next(
            j for j in dag.waiting_jobs if j.name == "gvcftyper"
        )
        assert f"--dbsnp {pipeline.dbsnp}" in str(gvcftyper_job.shell)

    def snv_apply_vcf(self, pipeline):
        """The small-variant model-apply intermediate for a pipeline"""
        name = (
            "sample-snv_apply.g.vcf.gz"
            if getattr(pipeline, "gvcf", False)
            else "sample-snv_apply.vcf.gz"
        )
        return pipeline.tmp_dir.joinpath(name)

    def test_ad_update_default(self):
        """A single AD-update job reads the model-apply
        intermediate and writes the final output VCF."""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()

        job_names, all_jobs = self._get_all_job_names(dag)
        assert job_names.count("sad-lad-update") == 1

        ad_update_job = next(j for j in all_jobs if j.name == "sad-lad-update")
        cmd_str = str(ad_update_job.shell)
        assert "sad_lad_update.py" in cmd_str
        assert f"--input_vcf {self.snv_apply_vcf(pipeline)}" in cmd_str
        assert f"--output_vcf {pipeline.output_vcf}" in cmd_str
        assert f"--threads {pipeline.cores}" in cmd_str
        assert ad_update_job.task_name == "ad-update"

        # Model apply writes the intermediate, not the final output
        apply_job = next(j for j in all_jobs if j.name == "model-apply")
        assert str(self.snv_apply_vcf(pipeline)) in str(apply_job.shell)

        # The AD-update job depends on model-apply
        assert dag.waiting_jobs[ad_update_job] == {apply_job}

    def test_no_ad_update_with_skip_small_variants(self):
        """No AD-update job when small variants are skipped"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True
        dag = pipeline.build_dag()

        job_names, _ = self._get_all_job_names(dag)
        assert "sad-lad-update" not in job_names

    def test_no_gvcftyper_without_gvcf(self):
        """Without --gvcf, no GVCFtyper job is added"""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()

        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job_names = [job.name for job in all_jobs]
        assert "gvcftyper" not in job_names

    def _second_dag_job(self, pipeline, name, sample_sex=SampleSex.FEMALE):
        """Build both DAGs and return the named job of the second.

        The first DAG has to be built first so that the short-read
        alignments and the ploidy JSON are stashed for the second.
        """
        pipeline.build_dag()
        pipeline.sample_sex = sample_sex
        dag = pipeline.build_second_dag()
        _, all_jobs = self._get_all_job_names(dag)
        return next(j for j in all_jobs if j.name == name)

    def build_segdup_cmd(self, tech):
        """Build the segdup-caller command string for a given platform"""
        pipeline = self.create_pipeline()
        pipeline.tech = tech
        pipeline.segdup_caller = []
        job = self._second_dag_job(pipeline, "segdup-caller")
        return str(job.shell)

    @pytest.mark.parametrize(
        "overrides, model, warns",
        [
            ({}, "NONE", True),
            ({"pcr_free": True}, "NONE", False),
            ({"pcr_indel_model": "hostile"}, "hostile", False),
            (
                {"pcr_free": True, "pcr_indel_model": "hostile"},
                "hostile",
                False,
            ),
        ],
    )
    @pytest.mark.parametrize(
        "platform, name", [("Ultima", "ULTIMA"), ("Axelios", "AXELIOS")]
    )
    def test_ultima_pcr_free(self, overrides, model, warns, platform, name):
        """An Ultima or AXELIOS bundle sets --pcr_free unless overridden"""
        pipeline = self.validated_pipeline(platform, **overrides)
        job = self._dnascope_job(pipeline)

        assert f"--pcr_indel_model {model}" in str(job.shell)
        assert self.warned(pipeline, name) is warns

    @pytest.mark.parametrize(
        "platform, name", [("Ultima", "ULTIMA"), ("AXELIOS", "AXELIOS")]
    )
    def test_ultima_skip_small_variants_does_not_warn(self, platform, name):
        pipeline = self.validated_pipeline(platform, skip_small_variants=True)
        assert not self.warned(pipeline, name)

    def test_pcr_free_help_names_axelios(self):
        help_text = SentieonPangenome.params["pcr_free"]["help"]
        assert "Ultima and AXELIOS" in help_text

    def fastq_rg_pipeline(self, tech, n_r1=1, n_r2=0):
        """A fastq-input pipeline ready for `validate_fastq_rg`"""
        pipeline = self.create_fastq_pipeline()
        pipeline.tech = tech
        pipeline.readgroup = "@RG\\tID:rg1\\tSM:sample1"
        pipeline.r1_fastq = [
            self.mock_dir / f"lane{i}_R1.fastq.gz" for i in range(n_r1)
        ]
        pipeline.r2_fastq = [
            self.mock_dir / f"lane{i}_R2.fastq.gz" for i in range(n_r2)
        ]
        return pipeline

    @pytest.mark.parametrize(
        "tech", ["Ultima", "ULTIMA", "Axelios", "AXELIOS"]
    )
    @pytest.mark.parametrize("n_r1", [1, 3])
    def test_single_end_fastq_is_accepted(self, tech, n_r1):
        """No `--r2_fastq` with a single-end model bundle"""
        pipeline = self.fastq_rg_pipeline(tech, n_r1=n_r1)
        pipeline.validate_fastq_rg()

        pipeline.logger.error.assert_not_called()
        pipeline.logger.warning.assert_not_called()
        pipeline.logger.info.assert_called_once_with(
            "Processing the fastq input as single-end reads"
        )

    @pytest.mark.parametrize("tech", ["Illumina", "Element", "UltimaPE"])
    def test_paired_end_fastq_is_accepted(self, tech):
        pipeline = self.fastq_rg_pipeline(tech, n_r1=2, n_r2=2)
        pipeline.validate_fastq_rg()

        pipeline.logger.error.assert_not_called()
        pipeline.logger.warning.assert_not_called()
        pipeline.logger.info.assert_not_called()

    def test_single_end_fastq_warns_with_a_paired_end_bundle(self):
        pipeline = self.fastq_rg_pipeline("Illumina")
        pipeline.validate_fastq_rg()

        pipeline.logger.error.assert_not_called()
        args = pipeline.logger.warning.call_args.args
        assert "Single-end fastq input with a model bundle for the %s" in (
            args[0]
        )
        assert args[1] == "ILLUMINA"

    @pytest.mark.parametrize("tech", ["UltimaPE", "ULTIMAPE"])
    def test_single_end_fastq_exits_with_ultima_pe(self, tech):
        pipeline = self.fastq_rg_pipeline(tech)
        with pytest.raises(SystemExit) as exc:
            pipeline.validate_fastq_rg()

        assert exc.value.code == 2
        message = pipeline.logger.error.call_args.args[0]
        assert "`--r2_fastq` is required" in message

    @pytest.mark.parametrize("tech", ["Ultima", "Axelios", "AXELIOS"])
    def test_r2_fastq_exits_with_a_single_end_bundle(self, tech):
        pipeline = self.fastq_rg_pipeline(tech, n_r2=1)
        with pytest.raises(SystemExit) as exc:
            pipeline.validate_fastq_rg()

        assert exc.value.code == 2
        args = pipeline.logger.error.call_args.args
        assert "`--r2_fastq` cannot be used" in args[0]
        assert args[1] == tech.upper()

    @pytest.mark.parametrize(
        "tech, n_r1, n_r2",
        [
            # Mixed single-end and paired-end files
            ("Illumina", 2, 1),
            ("Illumina", 1, 2),
            ("AXELIOS", 2, 1),
            # R2 files alone
            ("Illumina", 0, 1),
        ],
    )
    def test_unequal_fastq_counts_exit(self, tech, n_r1, n_r2):
        pipeline = self.fastq_rg_pipeline(tech, n_r1=n_r1, n_r2=n_r2)
        with pytest.raises(SystemExit) as exc:
            pipeline.validate_fastq_rg()

        assert exc.value.code == 2
        message = pipeline.logger.error.call_args.args[0]
        assert "does not equal the number of `--r2_fastq` files" in message

    def test_single_end_fastq_needs_a_readgroup(self):
        pipeline = self.fastq_rg_pipeline("AXELIOS")
        pipeline.readgroup = None
        with pytest.raises(SystemExit) as exc:
            pipeline.validate_fastq_rg()

        assert exc.value.code == 2

    def test_fastq_layout_is_not_checked_with_bam_input(self):
        pipeline = self.create_pipeline()
        pipeline.tech = "Illumina"
        pipeline.validate_fastq_rg()

        pipeline.logger.error.assert_not_called()
        pipeline.logger.warning.assert_not_called()

    def test_r2_fastq_help_names_single_end(self):
        help_text = SentieonPangenome.params["r2_fastq"]["help"]
        assert "single-end" in help_text
        # The hybrid pangenome pipeline still needs both files
        base_help = BasePangenome.params["r2_fastq"]["help"]
        assert "single-end" not in base_help

    def single_end_fastq_pipeline(self, tech="AXELIOS"):
        pipeline = self.create_fastq_pipeline()
        pipeline.r2_fastq = []
        pipeline.tech = tech
        return pipeline

    @pytest.mark.parametrize("single_cram", [False, True])
    def test_single_end_fastq_dag(self, single_cram):
        """Single-end fastq builds the jobs paired-end fastq does"""
        paired = self.create_fastq_pipeline()
        paired.single_cram = single_cram
        paired_names, _ = self._get_all_job_names(paired.build_dag())

        pipeline = self.single_end_fastq_pipeline()
        pipeline.single_cram = single_cram
        names, all_jobs = self._get_all_job_names(pipeline.build_dag())

        assert names == paired_names
        bwa = next(j for j in all_jobs if j.name == "bwa-extract")
        cmd = str(bwa.shell)
        r1 = pipeline.r1_fastq[0]
        # One fastq input (read with gzip or igzip), then pgutil extract
        assert cmd.count("-dc ") == 1
        assert f"gzip -dc {r1})' | sentieon pgutil extract" in cmd
        assert "R2" not in cmd and " -p " not in cmd

    def test_single_end_fastq_kmc_counts_r1_only(self):
        pipeline = self.single_end_fastq_pipeline()
        pipeline.dry_run = False
        kmer_prefix = self.mock_dir / "sample.fq"
        pipeline.build_kmc_job(kmer_prefix, 0)

        paths = (self.mock_dir / "sample.fq.paths").read_text()
        assert paths == f"{pipeline.r1_fastq[0]}\n"

    def test_other_platforms_keep_the_pcr_indel_model(self):
        pipeline = self.validated_pipeline("Illumina")
        job = self._dnascope_job(pipeline)

        assert "--pcr_indel_model CONSERVATIVE" in str(job.shell)
        assert not self.warned(pipeline)

    def validated_pipeline(self, platform, **overrides):
        """A pipeline that has read a bundle of the given platform"""
        bundle_info = {
            "minScriptVersion": "1.0.0",
            "pipeline": "Sentieon pangenome",
            "platform": platform,
            "SentieonVcfID": "population",
        }

        def fake_ar_load(path):
            if str(path).endswith("bundle_info.json"):
                return json.dumps(bundle_info).encode()
            return [
                "dnascope.model",
                "extract.model",
                "minimap2.model",
                "cnv.model",
            ]

        pipeline = self.create_pipeline()
        for key, value in overrides.items():
            setattr(pipeline, key, value)
        with patch("sentieon_cli.sentieon_pangenome.ar_load", fake_ar_load):
            pipeline.validate_bundle()
        return pipeline

    @staticmethod
    def _dnascope_job(pipeline):
        dag = pipeline.build_dag()
        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        return next(j for j in all_jobs if j.name == "dnascope")

    @staticmethod
    def warned(pipeline, name="ULTIMA") -> bool:
        message = f"`--pcr_free` is set automatically with {name} input."
        return any(
            c.args == (message,)
            for c in pipeline.logger.warning.call_args_list
        )

    @pytest.mark.parametrize("platform", ["Ultima", "AXELIOS", "Axelios"])
    def test_segdup_ultima_lowers_min_map_qual(self, platform):
        """Ultima and AXELIOS input override segdup-caller's default
        min_map_qual"""
        assert "--set main.min_map_qual=30" in self.build_segdup_cmd(platform)

    @pytest.mark.parametrize("platform", ["Illumina", "Ultima", "UltimaPE"])
    def test_expansion_runs_on_every_short_read_platform(self, platform):
        """`--expansion_catalog` is accepted whatever the short-read data"""
        catalog = self.mock_dir / "catalog.json"
        catalog.touch()
        pipeline = self.create_pipeline()
        pipeline.tech = platform
        pipeline.expansion_catalog = catalog

        pipeline.validate_expansion()
        job = self._second_dag_job(pipeline, "expansion-hunter")

        assert f"--reads {self.mock_bam} " in str(job.shell)

    def validate_expansion_with(self, platform, read_mode, skip=False):
        """Run `validate_expansion`; return the mocked read-mode check"""
        pipeline = self.create_pipeline()
        pipeline.tech = platform
        pipeline.expansion_catalog = self.mock_dir / "catalog.json"
        pipeline.skip_version_check = skip
        with patch(
            "sentieon_cli.sentieon_pangenome.require_versions"
        ), patch(
            "sentieon_cli.base_pangenome.check_expansion_hunter_read_mode",
            return_value=read_mode,
        ) as check:
            pipeline.validate_expansion()
        return check

    @pytest.mark.parametrize(
        "platform", ["Ultima", "ULTIMA", "Axelios", "AXELIOS"]
    )
    def test_expansion_on_ultima_needs_sentieon_fork(self, platform):
        """Single-end Ultima or AXELIOS data exits 2 with Illumina's
        ExpansionHunter"""
        with pytest.raises(SystemExit) as exc:
            self.validate_expansion_with(platform, read_mode=False)
        assert exc.value.code == 2

    @pytest.mark.parametrize("platform", ["Ultima", "AXELIOS"])
    def test_expansion_on_ultima_with_sentieon_fork(self, platform):
        check = self.validate_expansion_with(platform, read_mode=True)
        check.assert_called_once_with()

    @pytest.mark.parametrize(
        "platform, name", [("Ultima", "Ultima"), ("axelios", "AXELIOS")]
    )
    def test_expansion_fork_error_names_the_platform(self, platform, name):
        pipeline = self.create_pipeline()
        pipeline.tech = platform
        pipeline.expansion_catalog = self.mock_dir / "catalog.json"
        pipeline.skip_version_check = False
        with patch("sentieon_cli.sentieon_pangenome.require_versions"), patch(
            "sentieon_cli.base_pangenome.check_expansion_hunter_read_mode",
            return_value=False,
        ), pytest.raises(SystemExit):
            pipeline.validate_expansion()
        args = pipeline.logger.error.call_args.args
        assert "single-end %s data" in args[0]
        assert args[1] == name

    @pytest.mark.parametrize("platform", ["Illumina", "UltimaPE"])
    def test_expansion_on_paired_end_allows_any_build(self, platform):
        """Paired-end data does not need the fork, so nothing is checked"""
        check = self.validate_expansion_with(platform, read_mode=False)
        check.assert_not_called()

    def test_expansion_fork_check_honors_skip_version_check(self):
        check = self.validate_expansion_with(
            "Ultima", read_mode=False, skip=True
        )
        check.assert_not_called()

    def test_segdup_no_override_for_short_reads(self):
        """Non-Ultima input leaves the segdup-caller defaults alone"""
        assert "--set" not in self.build_segdup_cmd("Illumina")

    def test_segdup_command(self):
        """The short-read segdup-caller command built by the second DAG"""
        pipeline = self.create_pipeline()
        pipeline.segdup_caller = ["CFH", "CYP2D6", "SMN1"]
        job = self._second_dag_job(pipeline, "segdup-caller")

        assert str(job.shell) == (
            f"segdup-caller --short {self.mock_bam} "
            f"--reference {self.mock_ref} "
            f"--sr_model {self.mock_bundle} "
            f"--input_vcf {self.mock_vcf} "
            "--sex female "
            "--genes CFH,CYP2D6,SMN1 "
            f"--outdir {self.mock_dir}/output_segdups"
        )
        assert job.name == "segdup-caller"
        assert job.task_name == "segdup"
        assert job.threads == pipeline.cores

    def test_segdup_without_genes(self):
        """An empty gene list runs segdup-caller's own default set"""
        pipeline = self.create_pipeline()
        pipeline.segdup_caller = []
        job = self._second_dag_job(pipeline, "segdup-caller")

        assert "--genes" not in str(job.shell)

    def test_segdup_male_sample(self):
        """The estimated sex reaches segdup-caller"""
        pipeline = self.create_pipeline()
        pipeline.segdup_caller = []
        job = self._second_dag_job(
            pipeline, "segdup-caller", sample_sex=SampleSex.MALE
        )

        assert "--sex male" in str(job.shell)

    def test_no_segdup_job_by_default(self):
        """Without `--segdup_caller` there is no segdup job, or DAG 2"""
        pipeline = self.create_pipeline()
        pipeline.build_dag()
        pipeline.sample_sex = SampleSex.FEMALE

        assert pipeline.build_second_dag() is None

    def test_expansion_hunter_command(self):
        """The ExpansionHunter command built by the second DAG"""
        catalog = self.mock_dir / "catalog.json"
        catalog.touch()

        pipeline = self.create_pipeline()
        pipeline.expansion_catalog = catalog
        job = self._second_dag_job(pipeline, "expansion-hunter")

        assert str(job.shell) == (
            f"ExpansionHunter --reads {self.mock_bam} "
            f"--reference {self.mock_ref} "
            f"--variant-catalog {catalog} "
            "--sex female "
            f"--threads {pipeline.cores} "
            f"--output-prefix {self.mock_dir}/output_expansion"
        )
        assert job.name == "expansion-hunter"
        assert job.task_name == "expansion-hunter"
        assert job.threads == pipeline.cores

    def enable_t1k(self, pipeline):
        """Supply the T1K HLA and KIR reference files"""
        for name in ("hla_seq", "hla_coord", "kir_seq", "kir_coord"):
            (self.mock_dir / f"{name}.fa").touch()
        pipeline.t1k_hla_seq = self.mock_dir / "hla_seq.fa"
        pipeline.t1k_hla_coord = self.mock_dir / "hla_coord.fa"
        pipeline.t1k_kir_seq = self.mock_dir / "kir_seq.fa"
        pipeline.t1k_kir_coord = self.mock_dir / "kir_coord.fa"
        return pipeline

    def _get_deps(self, dag, job):
        """The dependencies of a job in a DAG"""
        return dag.waiting_jobs.get(job, set())

    def _get_dep_names(self, dag, job):
        """The names of a job's dependencies"""
        return {dep.name for dep in self._get_deps(dag, job)}

    def test_t1k_jobs_in_the_first_dag(self):
        """Both T1K gene groups add an extract and a genotyping job"""
        pipeline = self.enable_t1k(self.create_pipeline())
        dag = pipeline.build_dag()

        job_names, all_jobs = self._get_all_job_names(dag)
        for name in (
            "t1k-hla-extract",
            "t1k-hla",
            "t1k-kir-extract",
            "t1k-kir",
        ):
            assert name in job_names

        for tag in ("hla", "kir"):
            extract = next(
                j for j in all_jobs if j.name == f"t1k-{tag}-extract"
            )
            t1k = next(j for j in all_jobs if j.name == f"t1k-{tag}")
            assert self._get_deps(dag, t1k) == {extract}
            # With BAM/CRAM input the extract reads the user's alignment
            assert self._get_deps(dag, extract) == set()
            assert extract.task_name == "t1k"
            assert t1k.task_name == "t1k"

    def test_t1k_extract_command(self):
        """The HLA extract runs ReadWriter over the T1K locus"""
        pipeline = self.enable_t1k(self.create_pipeline())
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        extract = next(j for j in all_jobs if j.name == "t1k-hla-extract")
        assert str(extract.shell) == (
            f"sentieon driver --input {self.mock_bam} "
            f"--reference {self.mock_ref} --thread_count {pipeline.cores} "
            "--interval chr6:28510020-33480577 "
            f"--algo ReadWriter {self.mock_dir}/sample_hla.bam"
        )

    def test_t1k_command(self):
        """run-t1k reads the extracted BAM and writes next to the VCF"""
        pipeline = self.enable_t1k(self.create_pipeline())
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        t1k = next(j for j in all_jobs if j.name == "t1k-kir")
        assert str(t1k.shell) == (
            f"run-t1k --abnormalUnmapFlag -t {pipeline.cores} "
            "--preset kir-wgs "
            f"-f {self.mock_dir}/kir_seq.fa "
            f"-c {self.mock_dir}/kir_coord.fa "
            f"--od {self.mock_dir}/output_kir "
            f"-b {self.mock_dir}/sample_kir.bam"
        )

    def test_t1k_extract_depends_on_dedup_with_fastq_input(self):
        """With fastq input the extract waits for the bwa alignment"""
        pipeline = self.enable_t1k(self.create_fastq_pipeline())
        dag = pipeline.build_dag()

        _, all_jobs = self._get_all_job_names(dag)
        extract = next(j for j in all_jobs if j.name == "t1k-hla-extract")
        assert self._get_dep_names(dag, extract) == {"dedup-bwa"}
        assert str(self.mock_dir / "output_bwa_deduped.cram") in str(
            extract.shell
        )

    def test_no_t1k_jobs_by_default(self):
        """T1K runs only when its reference files are supplied"""
        pipeline = self.create_pipeline()
        job_names, _ = self._get_all_job_names(pipeline.build_dag())

        assert not [name for name in job_names if name.startswith("t1k")]

    def test_sr_alignments_stashed_with_bam_input(self):
        """The second DAG reads the short-read alignments off the pipeline"""
        pipeline = self.create_pipeline()
        pipeline.build_dag()

        assert pipeline.sr_alignments == [self.mock_bam]

    def test_sr_alignments_stashed_with_fastq_input(self):
        """With fastq input it is the deduplicated bwa alignment"""
        pipeline = self.create_fastq_pipeline()
        pipeline.build_dag()

        assert pipeline.sr_alignments == [
            self.mock_dir / "output_bwa_deduped.cram"
        ]

    def test_call_svs(self):
        """Test that PangenomeSV is added when --call_svs is enabled"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        dag = pipeline.build_dag()

        assert isinstance(dag, DAG)

        # The dnascope job should exist
        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job_names = [job.name for job in all_jobs]
        assert "dnascope" in job_names

        # Find the dnascope job and check its command includes
        # both DNAscope and PangenomeSV
        dnascope_job = None
        for job in all_jobs:
            if job.name == "dnascope":
                dnascope_job = job
                break
        assert dnascope_job is not None
        cmd_str = str(dnascope_job.shell)
        assert "--algo DNAscope" in cmd_str
        assert "--algo PangenomeSV" in cmd_str
        assert "--gfa_file" in cmd_str

        # SV output should use _sv.vcf.gz suffix
        sv_vcf = str(pipeline.output_vcf).replace(".vcf.gz", "_sv.vcf.gz")
        assert sv_vcf in cmd_str

    def test_call_svs_disabled_by_default(self):
        """Test that PangenomeSV is not added by default"""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()

        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        dnascope_job = None
        for job in all_jobs:
            if job.name == "dnascope":
                dnascope_job = job
                break
        assert dnascope_job is not None
        cmd_str = str(dnascope_job.shell)
        assert "--algo DNAscope" in cmd_str
        assert "--algo PangenomeSV" not in cmd_str

    def test_skip_small_variants(self):
        """Test that DNAscope, transfer, and model-apply are skipped"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True
        dag = pipeline.build_dag()

        assert isinstance(dag, DAG)

        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job_names = [job.name for job in all_jobs]
        assert "dnascope" not in job_names
        assert "model-apply" not in job_names
        assert "merge-trim-concat" not in job_names

    def test_skip_small_variants_with_call_svs(self):
        """Test SV-only mode: driver runs PangenomeSV without DNAscope"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True
        pipeline.call_svs = True
        dag = pipeline.build_dag()

        assert isinstance(dag, DAG)

        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        job_names = [job.name for job in all_jobs]

        # The driver job should still run for SV calling
        assert "dnascope" in job_names

        # Transfer and model-apply should be skipped
        assert "model-apply" not in job_names
        assert "merge-trim-concat" not in job_names

        # The driver command should have PangenomeSV but NOT DNAscope
        dnascope_job = None
        for job in all_jobs:
            if job.name == "dnascope":
                dnascope_job = job
                break
        assert dnascope_job is not None
        cmd_str = str(dnascope_job.shell)
        assert "--algo PangenomeSV" in cmd_str
        assert "--algo DNAscope" not in cmd_str

    def test_pangenome_check_jobs(self):
        """The graph checks sit between vg and everything downstream.

        A wrong `--pangenome_ref_name` is silent in `vg`: the sampled
        graph loses its reference paths and the GFA loses its rGFA tags,
        and `pgutil lift` then leaves every read unmapped.
        """
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()
        job_names, all_jobs = self._get_all_job_names(dag)

        assert "check-sample-gbz" in job_names
        assert "check-sample-gfa" in job_names

        check_gbz = next(j for j in all_jobs if j.name == "check-sample-gbz")
        check_gfa = next(j for j in all_jobs if j.name == "check-sample-gfa")
        haplotypes = next(j for j in all_jobs if j.name == "vg-haplotypes")
        gfa = next(j for j in all_jobs if j.name == "vg-convert-gfa")
        fasta = next(j for j in all_jobs if j.name == "vg-paths-fasta")
        mm2 = next(j for j in all_jobs if j.name == "mm2-lift")

        assert self._get_deps(dag, check_gbz) == {haplotypes}
        assert self._get_deps(dag, gfa) == {check_gbz}
        assert self._get_deps(dag, fasta) == {check_gbz}
        assert self._get_deps(dag, check_gfa) == {gfa}
        assert check_gfa in self._get_deps(dag, mm2)
        assert "vg-convert-gfa" not in self._get_dep_names(dag, mm2)

        # The checks share the log group of the jobs they guard
        assert check_gbz.task_name == haplotypes.task_name
        assert check_gfa.task_name == gfa.task_name

    def test_pangenome_check_commands(self):
        """The checks run the resolved name and prefix"""
        pipeline = self.create_pipeline()
        pipeline.pangenome_ref_name = "CHM13"
        pipeline.pangenome_contig_prefix = "CHM13#0#"
        dag = pipeline.build_dag()
        _, all_jobs = self._get_all_job_names(dag)

        gbz_cmd = str(
            next(j for j in all_jobs if j.name == "check-sample-gbz").shell
        )
        assert "sentieon_cli.pangenome_meta check-gbz" in gbz_cmd
        # runpy's duplicate-module warning is kept out of the job logs
        assert "-W ignore::RuntimeWarning:runpy" in gbz_cmd
        assert f"--gbz {self.mock_dir}/sample_pangenome.gbz" in gbz_cmd
        assert "--reference_name CHM13" in gbz_cmd
        # The `#` characters are shell-quoted in the rendered command
        assert "--contig_prefix 'CHM13#0#'" in gbz_cmd

        gfa_cmd = str(
            next(j for j in all_jobs if j.name == "check-sample-gfa").shell
        )
        assert "sentieon_cli.pangenome_meta check-gfa" in gfa_cmd
        assert f"--gfa {self.mock_dir}/sample-hap.gfa" in gfa_cmd
        assert "--reference_name CHM13" in gfa_cmd
        assert "--contig_prefix 'CHM13#0#'" in gfa_cmd

    def test_the_resolved_reference_name_reaches_vg(self):
        """`vg haplotypes` and `vg convert` use the resolved name"""
        pipeline = self.create_pipeline()
        pipeline.pangenome_ref_name = "CHM13"
        dag = pipeline.build_dag()
        _, all_jobs = self._get_all_job_names(dag)

        haplotypes = str(
            next(j for j in all_jobs if j.name == "vg-haplotypes").shell
        )
        assert "--set-reference CHM13" in haplotypes
        convert = str(
            next(j for j in all_jobs if j.name == "vg-convert-gfa").shell
        )
        assert "-Q CHM13" in convert

    def _get_all_job_names(self, dag):
        """Helper to get all job names from a DAG"""
        all_jobs = list(dag.waiting_jobs.keys()) + list(dag.ready_jobs.keys())
        return [job.name for job in all_jobs], all_jobs

    def _build_cnv_dag(self, pipeline, sample_sex=SampleSex.FEMALE):
        """Build the second DAG, which holds the sex-aware CNV jobs.

        The first DAG has to be built first so that the CNV input
        alignments are stashed for the second DAG.
        """
        pipeline.build_dag()
        pipeline.sample_sex = sample_sex
        return pipeline.build_second_dag()

    def validate_cnv(self, pipeline):
        """Run the CNV validation with the reference index parsed"""
        pipeline.validate_cnv()

    @pytest.mark.parametrize(
        "sample_sex", [None, SampleSex.MALE, SampleSex.FEMALE]
    )
    def test_validate_cnv_requires_a_par_bed(self, sample_sex):
        # The mock reference is not a recognized build, so no packaged
        # PAR BED file can be selected and validation stops the run
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.sample_sex = sample_sex

        with pytest.raises(SystemExit) as excinfo:
            self.validate_cnv(pipeline)
        assert excinfo.value.code == 2

    def test_validate_cnv_accepts_the_par_bed_argument(self):
        par_bed = self.mock_dir / "par.bed"
        par_bed.write_text("chrX\t10000\t2781479\n")

        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.par_bed = par_bed

        self.validate_cnv(pipeline)  # no SystemExit

        assert pipeline.cnv_par_bed == par_bed

    def test_validate_cnv_needs_no_par_bed_without_call_svs(self):
        pipeline = self.create_pipeline()

        self.validate_cnv(pipeline)  # no SystemExit

        assert pipeline.cnv_par_bed is None

    def test_validate_cnv_needs_no_par_bed_without_a_cnv_model(self):
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.has_cnv_model = False

        self.validate_cnv(pipeline)  # no SystemExit

        assert pipeline.cnv_par_bed is None

    def test_cnv_jobs_with_call_svs(self):
        """CNV jobs run in the second DAG when --call_svs is enabled"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        first_dag = pipeline.build_dag()

        # CNV calling is sex-aware, so it is not in the first DAG
        first_job_names, _ = self._get_all_job_names(first_dag)
        assert "cnvscope" not in first_job_names
        assert "cnv-model-apply" not in first_job_names
        assert "indel2cnv" not in first_job_names
        assert "combine-cnv" not in first_job_names

        pipeline.sample_sex = SampleSex.FEMALE
        dag = pipeline.build_second_dag()
        job_names, _ = self._get_all_job_names(dag)
        assert "cnvscope" in job_names
        assert "cnv-model-apply" in job_names
        assert "indel2cnv" in job_names
        assert "combine-cnv" in job_names

    def test_cnv_jobs_not_present_without_call_svs(self):
        """Test that CNV jobs are not added by default"""
        pipeline = self.create_pipeline()
        dag = pipeline.build_dag()

        job_names, _ = self._get_all_job_names(dag)
        assert "cnvscope" not in job_names
        assert "cnv-model-apply" not in job_names
        assert "indel2cnv" not in job_names
        assert "combine-cnv" not in job_names

        # And no second DAG at all, as nothing consumes the sample sex
        pipeline.sample_sex = SampleSex.FEMALE
        assert pipeline.build_second_dag() is None

    def test_second_dag_needed_for_cnv_only(self):
        """CNV calling alone triggers the second DAG"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True

        assert pipeline._cnv_in_second_dag() is True
        assert pipeline._needs_second_dag() is True

    def test_no_second_dag_without_a_sex_aware_caller(self):
        """No second DAG when nothing consumes the sample sex"""
        pipeline = self.create_pipeline()

        assert pipeline._cnv_in_second_dag() is False
        assert pipeline._needs_second_dag() is False

    def test_ploidy_estimation_runs_with_sample_sex(self):
        """--sample_sex overrides the estimate, which still runs"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.sample_sex = SampleSex.FEMALE

        job_names, _ = self._get_all_job_names(pipeline.build_dag())
        assert "estimate-ploidy" in job_names

    def test_ploidy_estimation_runs_without_sex_aware_callers(self):
        """The ploidy JSON is written by every run"""
        pipeline = self.create_pipeline()

        assert pipeline._needs_second_dag() is False
        job_names, all_jobs = self._get_all_job_names(pipeline.build_dag())
        assert "estimate-ploidy" in job_names

        ploidy_job = next(j for j in all_jobs if j.name == "estimate-ploidy")
        cmd_str = str(ploidy_job.shell)
        assert "estimate_ploidy.py" in cmd_str
        assert str(pipeline.ploidy_json) in cmd_str
        assert str(pipeline.ploidy_json).endswith("output_ploidy.json")

    def test_ploidy_estimation_runs_with_skip_small_variants(self):
        """The ploidy job precedes the SV-only early return"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True

        job_names, _ = self._get_all_job_names(pipeline.build_dag())
        assert "estimate-ploidy" in job_names

    def test_cnv_jobs_with_skip_small_variants(self):
        """Test CNV jobs are added in SV-only mode"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True
        pipeline.call_svs = True
        dag = self._build_cnv_dag(pipeline)

        job_names, _ = self._get_all_job_names(dag)
        assert "cnvscope" in job_names
        assert "cnv-model-apply" in job_names
        assert "indel2cnv" in job_names
        assert "combine-cnv" in job_names

    def test_call_svs_without_cnv_model(self):
        """SVs run but CNV jobs are skipped when bundle lacks cnv.model"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.has_cnv_model = False
        dag = pipeline.build_dag()

        job_names, all_jobs = self._get_all_job_names(dag)

        # PangenomeSV still runs
        assert "dnascope" in job_names
        dnascope_job = next(j for j in all_jobs if j.name == "dnascope")
        cmd_str = str(dnascope_job.shell)
        assert "--algo PangenomeSV" in cmd_str

        # CNV jobs are skipped
        assert "cnvscope" not in job_names
        assert "cnv-model-apply" not in job_names
        assert "indel2cnv" not in job_names
        assert "combine-cnv" not in job_names

        # And there is no second DAG either
        pipeline.sample_sex = SampleSex.FEMALE
        assert pipeline.build_second_dag() is None

    def test_call_svs_without_cnv_model_skip_small_variants(self):
        """SV-only mode: SVs run but CNV jobs are skipped without cnv.model"""
        pipeline = self.create_pipeline()
        pipeline.skip_small_variants = True
        pipeline.call_svs = True
        pipeline.has_cnv_model = False

        assert self._build_cnv_dag(pipeline) is None

    def test_cnvscope_command(self):
        """Test CNVscope driver command has correct algo and model"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        dag = self._build_cnv_dag(pipeline)

        _, all_jobs = self._get_all_job_names(dag)
        cnvscope_job = None
        for job in all_jobs:
            if job.name == "cnvscope":
                cnvscope_job = job
                break
        assert cnvscope_job is not None
        cmd_str = str(cnvscope_job.shell)
        assert "--algo CNVscope" in cmd_str
        assert "cnv.model" in cmd_str
        # Sex-aware calling of a female sample needs no PAR BED file
        assert "--sex F" in cmd_str
        assert "--par" not in cmd_str
        # Per-probe debugging output lands next to the CNV VCF
        probes = str(self.mock_vcf).replace(".vcf.gz", "_cnv.probes")
        assert f"--dump_probes {probes}" in cmd_str
        # Input should be the sample BAM (BAM input mode)
        assert str(pipeline.sample_input[0]) in cmd_str

    def test_cnvscope_command_male_sample(self):
        """A male sample is called with the PAR BED file"""
        par_bed = self.mock_dir / "par.bed"
        par_bed.touch()

        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.cnv_par_bed = par_bed
        dag = self._build_cnv_dag(pipeline, sample_sex=SampleSex.MALE)

        _, all_jobs = self._get_all_job_names(dag)
        cnvscope_job = next(j for j in all_jobs if j.name == "cnvscope")
        cmd_str = str(cnvscope_job.shell)
        assert "--sex M" in cmd_str
        assert f"--par {par_bed}" in cmd_str

    def test_cnv_model_apply_command(self):
        """Test CNVModelApply driver command"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        dag = self._build_cnv_dag(pipeline)

        _, all_jobs = self._get_all_job_names(dag)
        job = None
        for j in all_jobs:
            if j.name == "cnv-model-apply":
                job = j
                break
        assert job is not None
        cmd_str = str(job.shell)
        assert "--algo CNVModelApply" in cmd_str
        assert "cnv.model" in cmd_str
        # The rejected segments are written too
        assert "--emit_conf 0 " in cmd_str

    def test_indel2cnv_command(self):
        """Test indel2cnv script command"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        dag = self._build_cnv_dag(pipeline)

        _, all_jobs = self._get_all_job_names(dag)
        job = None
        for j in all_jobs:
            if j.name == "indel2cnv":
                job = j
                break
        assert job is not None
        cmd_str = str(job.shell)
        assert "indel2cnv.py" in cmd_str
        assert str(pipeline.reference) in cmd_str

    def test_combine_cnv_command(self):
        """Test combine_cnv script command"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        dag = self._build_cnv_dag(pipeline)

        _, all_jobs = self._get_all_job_names(dag)
        job = None
        for j in all_jobs:
            if j.name == "combine-cnv":
                job = j
                break
        assert job is not None
        cmd_str = str(job.shell)
        assert "combine_cnv.py" in cmd_str
        assert "--cnv" in cmd_str
        assert "--converted" in cmd_str
        # CNVModelApply keeps the rejected segments, so there is no raw VCF
        assert "--raw" not in cmd_str
        # A bundle without `combine_cnv.json` leaves the script its defaults
        assert "--preset" not in cmd_str
        # The same ploidy as CNVscope, a female sample
        assert "--sex F" in cmd_str
        assert "--par" not in cmd_str
        # Output should use _cnv.vcf.gz suffix
        cnv_vcf = str(pipeline.output_vcf).replace(".vcf.gz", "_cnv.vcf.gz")
        assert cnv_vcf in cmd_str

    BUNDLE_MEMBERS = [
        "dnascope.model",
        "extract.model",
        "minimap2.model",
        "cnv.model",
    ]

    def write_bundle(self, members, platform):
        """Write the model bundle with `members` and a bundle_info.json"""
        bundle_info = {
            "minScriptVersion": "1.0.0",
            "pipeline": "Sentieon pangenome",
            "platform": platform,
            "SentieonVcfID": "population",
        }
        write_bundle(
            self.mock_bundle,
            {
                "bundle_info.json": json.dumps(bundle_info).encode(),
                **{name: b"" for name in members},
            },
        )

    def bundle_combine_cnv_shell(self):
        """The combine-cnv command for the bundle on disk"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.validate_bundle()
        dag = self._build_cnv_dag(pipeline)

        _, all_jobs = self._get_all_job_names(dag)
        job = next(j for j in all_jobs if j.name == "combine-cnv")
        return str(job.shell)

    @pytest.mark.parametrize("platform", ["Illumina", "Ultima"])
    def test_combine_cnv_bundle_preset(self, platform):
        """The bundle's `combine_cnv.json` is the preset"""
        self.write_bundle(self.BUNDLE_MEMBERS + ["combine_cnv.json"], platform)

        shell = self.bundle_combine_cnv_shell()
        assert f"--preset {self.mock_bundle}/combine_cnv.json " in shell

    @pytest.mark.parametrize("platform", ["Illumina", "Ultima"])
    def test_combine_cnv_without_a_bundle_preset(self, platform):
        """Without one the script uses its defaults, whatever the platform"""
        self.write_bundle(self.BUNDLE_MEMBERS, platform)

        assert "--preset" not in self.bundle_combine_cnv_shell()

    def test_combine_cnv_male_sample(self):
        """A male sample is combined with the PAR BED file"""
        par_bed = self.mock_dir / "par.bed"
        par_bed.touch()

        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.cnv_par_bed = par_bed
        dag = self._build_cnv_dag(pipeline, sample_sex=SampleSex.MALE)

        _, all_jobs = self._get_all_job_names(dag)
        job = next(j for j in all_jobs if j.name == "combine-cnv")
        assert f"--sex M --par {par_bed}" in str(job.shell)

    def test_cnv_with_skip_model_apply(self):
        """Test CNV jobs are added even with skip_model_apply"""
        pipeline = self.create_pipeline()
        pipeline.call_svs = True
        pipeline.skip_model_apply = True
        first_job_names, _ = self._get_all_job_names(pipeline.build_dag())
        assert "model-apply" not in first_job_names

        pipeline.sample_sex = SampleSex.FEMALE
        dag = pipeline.build_second_dag()

        job_names, _ = self._get_all_job_names(dag)
        assert "cnvscope" in job_names
        assert "cnv-model-apply" in job_names
        assert "indel2cnv" in job_names
        assert "combine-cnv" in job_names

    def test_validate_bundle_dnascope_model_with_skip_small_variants(self):
        """`dnascope.model` is only needed for small-variant calling"""
        bundle_info = {
            "minScriptVersion": "1.0.0",
            "pipeline": "Sentieon pangenome",
            "platform": "Illumina",
            "SentieonVcfID": "population",
        }

        def fake_ar_load(path):
            if str(path).endswith("bundle_info.json"):
                return json.dumps(bundle_info).encode()
            return ["extract.model", "minimap2.model", "cnv.model"]

        with patch(
            "sentieon_cli.sentieon_pangenome.ar_load", fake_ar_load
        ):
            pipeline = self.create_pipeline()
            with pytest.raises(SystemExit) as excinfo:
                pipeline.validate_bundle()
            assert excinfo.value.code == 2

            pipeline = self.create_pipeline()
            pipeline.skip_small_variants = True
            pipeline.validate_bundle()  # no SystemExit
