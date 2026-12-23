"""
Sentieon's pangenome alignment and variant calling pipeline
"""

import argparse
import copy
import json
import pathlib
import sys
from typing import Dict, List, Optional, Set, Union

import packaging.version

from importlib.resources import files

from . import command_strings as cmds
from .archive import ar_load
from .base_pangenome import BasePangenome
from .dag import DAG
from .driver import (
    BaseAlgo,
    DNAscope,
    PangenomeSV,
    ReadWriter,
)
from .job import Job
from .logging import get_logger
from .shell_pipeline import Command, Pipeline
from .stages.alignment import (
    lane_path,
    BwaExtractStage,
    PANGENOME_BWA_K,
    find_unzip,
)
from .stages.base import StageContext, driver_job
from .stages.calling_flow import (
    HAP_TABLE,
    CallingFlow,
    FlowFiles,
    check_calling_flow,
    load_calling_flow,
)
from .stages.cnv import CNV_MIN_VERSIONS
from .stages.dedup import DedupStage
from .stages.expansion import EXPANSION_MIN_VERSIONS
from .stages.metrics import MetricsPaths, MetricsStage
from .stages.ploidy import PloidyStage
from .stages.segdup import SEGDUP_MIN_VERSIONS
from .stages.small_variants import (
    ApplySpec,
    DEFAULT_GQ_BANDS,
    DNAscopeStage,
    GQ_BANDS_PARAM,
    GVCFtyperStage,
    PostSpec,
    TransferApplyStage,
    TransferSpec,
    dnascope_pcr_indel_model,
)
from .stages.transfer import TransferConfig
from .stages.ultima_pe import (
    AXELIOS_PLATFORM,
    SINGLE_END_PLATFORMS,
    ULTIMA_PE_PLATFORM,
    ULTIMA_PLATFORM,
    ULTIMA_PLATFORMS,
    bundle_calling_flow,
    validate_ultima_pe,
    with_read_tables,
)
from .stages.hap_table import (
    HapTableResult,
    HapTableStage,
    PrimaryIndexStage,
)
from .util import (
    __version__,
    check_kmc_patch,
    default_pcr_free,
    parse_rg_line,
    path_arg,
    require_versions,
    split_alignment,
    total_memory,
)
from .shard import (
    determine_shards_from_fai,
    parse_fai,
)

# Peak memory, in GB, of vg haplotypes on the HPRC v2.0 and v2.1 graphs
# (about 60 with vg 1.78.0, up to 92 with a build that samples in parallel)
# and of one bwa-extract lane (about 20), measured on HG002 and HG005.
# vg-haplotypes runs alongside bwa only if the two fit together.
VG_HAPLOTYPES_MEM_GB = 100
BWA_LANE_MEM_GB = 32

SENT_PANGENOME_MIN_VERSIONS = {
    "kmc": None,
    "sentieon driver": packaging.version.Version("202503.02"),
    "vg": None,
    "bcftools": packaging.version.Version("1.22"),
    # `samtools view -N ^FILE`, which drops the secondary and
    # supplementary records of the extracted single-end reads
    "samtools": packaging.version.Version("1.19"),
}

# Bundles from this version on select the single-CRAM flow: the bwa and
# lifted minimap2 alignments are written to one output alignment file
SINGLE_CRAM_BUNDLE_VERSION = packaging.version.Version("2.0")
SINGLE_CRAM_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202503.05"),
}

logger = get_logger(__name__)


class SentieonPangenome(BasePangenome):
    """The Sentieon pangenome pipeline"""

    params = copy.deepcopy(BasePangenome.params)
    params.update(
        {
            # Required arguments
            "readgroup": {
                "help": "Readgroup information for the fastq files.",
            },
            "sample_input": {
                "flags": ["-i", "--sample_input"],
                "nargs": "*",
                "help": "sample BAM or CRAM file.",
                "type": path_arg(exists=True, is_file=True),
            },
            "pop_vcf": {
                "flags": ["--pop_vcf"],
                "help": (
                    "A VCF containing annotations for use with DNAModelApply."
                ),
                "type": path_arg(exists=True, is_file=True),
                "required": True,
            },
            # Additional arguments
            "bed": {
                "flags": ["-b", "--bed"],
                "help": (
                    "Region BED file. Supplying this file will limit variant "
                    "calling to the intervals inside the BED file."
                ),
                "type": path_arg(exists=True, is_file=True),
            },
            "call_svs": {
                "help": "Call structural and copy number variants.",
                "action": "store_true",
            },
            "gvcf": {
                "flags": ["-g", "--gvcf"],
                "help": "Generate a gVCF output file.",
                "action": "store_true",
            },
            "gq_bands": GQ_BANDS_PARAM,
            "skip_metrics": {
                "help": "Skip metrics collection and multiQC",
                "action": "store_true",
            },
            "skip_multiqc": {
                "help": "Skip multiQC report generation",
                "action": "store_true",
            },
            # Hidden arguments
            "skip_pop_vcf_id_check": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "skip_model_apply": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "skip_small_variants": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "no_split_alignment": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
        }
    )
    params["pcr_free"]["help"] = (
        "Use arguments for PCR-free data processing. Set automatically with "
        "Ultima and AXELIOS model bundles."
    )

    params["r2_fastq"]["help"] = (
        "Sample R2 fastq files, one for every R1 file. Omit with single-end "
        "reads."
    )

    positionals = BasePangenome.positionals

    def __init__(self) -> None:
        super().__init__()
        self.readgroup: Optional[str] = None
        self.sample_input: List[pathlib.Path] = []
        self.pop_vcf: Optional[pathlib.Path] = None
        self.bed: Optional[pathlib.Path] = None
        self.call_svs = False
        self.gvcf = False
        self.gq_bands = DEFAULT_GQ_BANDS
        self.extract_model_name = "extract.model"
        self.skip_metrics = False
        self.skip_multiqc = False
        self.skip_pop_vcf_id_check: bool = False
        self.skip_model_apply = False
        self.no_split_alignment = False
        self.skip_small_variants = False
        # Set by `validate_bundle`
        self.single_cram = False
        # The calling steps the bundle declares, if any
        self.bundle_flow: Optional[CallingFlow] = None

    def _cnv_in_second_dag(self) -> bool:
        """CNV calling runs in the second, sex-aware DAG"""
        return self.call_svs and self.has_cnv_model

    def _needs_second_dag(self) -> bool:
        """The run has jobs that depend on the estimated sample sex"""
        return bool(
            self.expansion_catalog
            or self.segdup_caller is not None
            or self._cnv_in_second_dag()
        )

    def validate(self) -> None:
        """Validate pipeline inputs"""
        self.validate_ref()
        self.fai_data = parse_fai(pathlib.Path(str(self.reference) + ".fai"))
        self.shards = determine_shards_from_fai(
            self.fai_data, 10 * 1000 * 1000
        )
        # Before `validate_bundle`, which picks the bundle's
        # `extract.<pangenome_ref_name>.model` member by the resolved name
        self.resolve_pangenome_reference()
        self.load_pop_vcf_header(self.pop_vcf)

        self.validate_bundle()
        self.validate_fastq_rg()
        self.validate_output_vcf()
        self.collect_readgroups()

        if not self.sample_input and not self.r1_fastq:
            self.logger.error(
                "Please supply either the `--sample_input` or `--r1_fastq` "
                "and `--readgroups` arguments"
            )
            sys.exit(2)

        if self.sample_input and self.r1_fastq:
            self.logger.error(
                "Supplying both `--r1_fastq` and `--sample_input` is not "
                "supported"
            )
            sys.exit(2)

        if self.r1_fastq:
            self.validate_bwa_index()

        self.validate_segdup()
        self.validate_expansion()
        self.validate_t1k()
        self.validate_cnv()

        require_versions(
            SENT_PANGENOME_MIN_VERSIONS, skip=self.skip_version_check
        )
        if self.single_cram:
            require_versions(
                SINGLE_CRAM_MIN_VERSIONS, skip=self.skip_version_check
            )

        if not self.skip_version_check and self.sample_input:
            if not check_kmc_patch("kmc"):
                self.logger.error(
                    "Error: The 'kmc' executable in the PATH does not "
                    "support reading from stdin. Please ensure "
                    "you are using the patched version of KMC from "
                    "https://github.com/Sentieon/KMC/releases."
                )
                sys.exit(2)

        if self.bed is None:
            self.logger.info(
                "A BED file is recommended to avoid variant calling "
                "across decoy and unplaced contigs."
            )

        self.validate_pangenome_contig_lengths()

    def validate_segdup(self) -> None:
        if self.segdup_caller is None:
            return

        if len(self.sample_input) > 1:
            self.logger.error(
                "`--segdup_caller` accepts only a single `--sample_input` "
                "BAM/CRAM file."
            )
            sys.exit(2)

        if self.skip_small_variants:
            self.logger.error(
                "`--segdup_caller` requires the small-variant VCF as "
                "`--input_vcf` and cannot be combined with "
                "`--skip_small_variants`."
            )
            sys.exit(2)

        require_versions(SEGDUP_MIN_VERSIONS, skip=self.skip_version_check)

    def validate_expansion(self) -> None:
        if self.expansion_catalog is None:
            return

        if len(self.sample_input) > 1:
            self.logger.error(
                "`--expansion_catalog` accepts only a single `--sample_input` "
                "BAM/CRAM file."
            )
            sys.exit(2)

        require_versions(EXPANSION_MIN_VERSIONS, skip=self.skip_version_check)
        self.validate_expansion_platform(self.tech)

    def validate_cnv(self) -> None:
        """Validate the arguments used for sex-aware CNV calling"""
        # `validate_bundle` has already set `self.has_cnv_model`
        cnv_will_run = self._cnv_in_second_dag()
        self.resolve_cnv_par_bed(self.fai_data, self.par_bed, cnv_will_run)
        if not cnv_will_run:
            return

        # A PAR BED file is required for CNV calling, whatever the sex
        self.validate_cnv_par(True)

        require_versions(CNV_MIN_VERSIONS, skip=self.skip_version_check)

    def validate_bundle(self) -> None:
        self.required(self.pop_vcf, "pop_vcf")
        self.required(self.gbz, "gbz")
        bundle_info_bytes = ar_load(
            str(self.model_bundle) + "/bundle_info.json"
        )
        if isinstance(bundle_info_bytes, list):
            bundle_info_bytes = b"{}"

        bundle_info = json.loads(bundle_info_bytes.decode())
        try:
            req_version = packaging.version.Version(
                bundle_info["minScriptVersion"]
            )
            bundle_pipeline = bundle_info["pipeline"]
            self.tech: str = bundle_info["platform"].upper()
            bundle_vcf_id = bundle_info["SentieonVcfID"]
        except KeyError:
            self.logger.error(
                "The model bundle does not have the expected attributes"
            )
            sys.exit(2)
        if req_version > packaging.version.Version(__version__):
            self.logger.error(
                "The model bundle requires version %s or later of the "
                "sentieon-cli.",
                req_version,
            )
            sys.exit(2)
        if bundle_pipeline != "Sentieon pangenome":
            self.logger.error("The model bundle is for a different pipeline.")
            sys.exit(2)
        try:
            bundle_version = packaging.version.Version(
                str(bundle_info.get("bundleVersion", "1.0"))
            )
        except packaging.version.InvalidVersion:
            self.logger.error(
                "The model bundle has an invalid bundleVersion: '%s'",
                bundle_info.get("bundleVersion"),
            )
            sys.exit(2)
        self.single_cram = bundle_version >= SINGLE_CRAM_BUNDLE_VERSION
        if self.single_cram:
            self.logger.info(
                "Model bundle version %s: writing a single alignment file",
                bundle_version,
            )
        self.pcr_free = default_pcr_free(
            self.logger,
            self.tech,
            pcr_free=self.pcr_free,
            pcr_indel_model=self.pcr_indel_model,
            skip_small_variants=self.skip_small_variants,
            pcr_free_platforms=ULTIMA_PLATFORMS + (AXELIOS_PLATFORM,),
        )

        bundle_members = set(ar_load(str(self.model_bundle)))

        # Prefer a reference-specific extract model. Fall back to the generic
        # 'extract.model' only for the default 'GRCh38' reference so that
        # existing bundles continue to work.
        extract_candidate = f"extract.{self.pangenome_ref_name}.model"
        if extract_candidate in bundle_members:
            self.extract_model_name = extract_candidate
        elif self.pangenome_ref_name == "GRCh38":
            self.extract_model_name = "extract.model"
        else:
            self.extract_model_name = extract_candidate

        # `dnascope.model` is only used for small-variant calling
        if (
            (
                "dnascope.model" not in bundle_members
                and not self.skip_small_variants
            )
            or self.extract_model_name not in bundle_members
            or "minimap2.model" not in bundle_members
        ):
            self.logger.error(
                "Expected model files not found in the model bundle file"
            )
            sys.exit(2)
        self.bundle_flow = load_calling_flow(self.logger, bundle_info)
        flow = self.calling_flow()
        if flow is not None:
            check_calling_flow(
                self.logger, flow, bundle_members, haplotypes=True
            )
        if self.tech == ULTIMA_PE_PLATFORM and not self.skip_small_variants:
            validate_ultima_pe(self.logger, bed=self.bed)
        if flow is not None:
            require_versions(
                flow.min_versions, skip=self.skip_version_check
            )

        self.has_cnv_model = "cnv.model" in bundle_members
        self.has_combine_preset = "combine_cnv.json" in bundle_members
        if self.call_svs and not self.has_cnv_model:
            self.logger.warning(
                "The model bundle does not contain a 'cnv.model' file. "
                "CNV calling with CNVscope will be skipped; SV calling with "
                "PangenomeSV will still run."
            )

        if not self.skip_pop_vcf_id_check:
            self.check_pop_vcf_id(bundle_vcf_id)

    def validate_fastq_rg(self) -> None:
        # Paired-end reads have an R2 file for every R1 file; single-end
        # reads have no R2 files. A mix of the two is not supported.
        if self.r2_fastq and len(self.r1_fastq) != len(self.r2_fastq):
            self.logger.error(
                "The number of input `--r1_fastq` files does not equal the "
                "number of `--r2_fastq` files. Supply an R2 file for every "
                "R1 file, or no `--r2_fastq` files with single-end reads."
            )
            sys.exit(2)

        if (len(self.r1_fastq) > 0 and not self.readgroup) or (
            self.readgroup and len(self.r1_fastq) < 1
        ):
            self.logger.error(
                "`--r1_fastq` and `--readgroup` are required with fastq "
                "input, and `--r2_fastq` with paired-end reads. `--readgroup` "
                "cannot be used with bam/cram input."
            )
            sys.exit(2)

        self.validate_fastq_layout()

    def validate_fastq_layout(self) -> None:
        """Check the fastq read layout against the model bundle's platform"""
        if not self.r1_fastq:
            return

        platform = self.tech.upper()
        if self.r2_fastq:
            if self.single_end():
                self.logger.error(
                    "The model bundle is for single-end %s reads. "
                    "`--r2_fastq` cannot be used with it.",
                    platform,
                )
                sys.exit(2)
            return

        if platform == ULTIMA_PE_PLATFORM:
            self.logger.error(
                "The model bundle is for paired-end UltimaPE reads. "
                "`--r2_fastq` is required with it."
            )
            sys.exit(2)
        if not self.single_end():
            self.logger.warning(
                "Single-end fastq input with a model bundle for the %s "
                "platform. Its models are expected to be used with "
                "paired-end reads.",
                platform,
            )
        self.logger.info("Processing the fastq input as single-end reads")

    def collect_readgroups(self) -> None:
        """Collect readgroup tags"""
        self.bam_readgroups: List[Dict[str, str]] = []
        for aln in self.sample_input:
            aln_rgs = cmds.get_rg_lines(aln, self.dry_run)
            for rg_line in aln_rgs:
                self.bam_readgroups.append(parse_rg_line(rg_line))
                break  # currently just the first RG line for each input

        self.fastq_readgroup: Dict[str, str] = {}
        if not self.readgroup:
            return

        try:
            parsed_rg = parse_rg_line(self.readgroup.replace(r"\t", "\t"))
        except ValueError as e:
            self.logger.error(
                "Invalid --readgroup value '%s': %s", self.readgroup, e
            )
            sys.exit(2)
        if not parsed_rg.get("ID"):
            self.logger.error(
                "Readgroup '%s' does not have a RGID tag",
                self.readgroup,
            )
            sys.exit(2)
        if parsed_rg.get("SM", None) is None:
            self.logger.error(
                "Readgroup '%s' does not have a RGSM tag",
                self.readgroup,
            )
        self.fastq_readgroup = parsed_rg

    def configure(self) -> None:
        """Configure pipeline parameters"""
        # bwa and minimap2 run as one lane per NUMA node (pieces of at most
        # 64 CPUs, as in DNAscope) on large machines with fastq input
        if self.r1_fastq and not self.no_split_alignment:
            self.numa_nodes = split_alignment(self.cores)

    def build_dag(self) -> DAG:
        """Build the first DAG for the Sentieon pangenome pipeline"""
        bundle = self.required(self.model_bundle, "model_bundle")

        ctx = self.stage_context()

        self.logger.info("Building the Sentieon pangenome DAG")
        dag = DAG()

        # Output files
        suffix = "bam" if self.bam_format else "cram"
        out_bwa_aln = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", f"_bwa_deduped.{suffix}")
        )
        out_mm2_aln = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", f"_mm2_deduped.{suffix}")
        )
        out_gvcf = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", ".g.vcf.gz")
        )
        # The single-CRAM flow's only alignment output
        out_aln = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", f"_deduped.{suffix}")
        )

        # Intermediate file paths
        bwa_bam = self.tmp_dir.joinpath("sample-bwa.bam")
        ext_fastq = self.tmp_dir.joinpath("sample-bwa.fq.gz")
        kmer_prefix = self.tmp_dir.joinpath("sample.fq")
        kmer_file = pathlib.Path(str(kmer_prefix) + ".kff")
        sample_pangenome = self.tmp_dir.joinpath("sample_pangenome.gbz")
        sample_gfa = self.tmp_dir.joinpath("sample-hap.gfa")
        sample_fasta = self.tmp_dir.joinpath("sample-hap.fa")
        mm2_bam = self.tmp_dir.joinpath("sample-mm2.bam")
        # Single-CRAM flow with BAM/CRAM input: the reads pgutil extract
        # does not extract
        linear_bam = self.tmp_dir.joinpath("sample-linear.bam")
        # Single-CRAM flow with single-end BAM/CRAM input: the secondary
        # and supplementary records, which bypass pgutil extract, and those
        # of them that do not belong to an extracted read
        flagged_bam = self.tmp_dir.joinpath("sample-flagged.bam")
        kept_flagged_bam = self.tmp_dir.joinpath("sample-flagged-kept.bam")
        if not self.r1_fastq and not self.single_cram:
            # with bam/cram input, output the realigned bam/cram
            mm2_bam = pathlib.Path(
                str(ctx.output_vcf).replace(
                    ".vcf.gz", f"_mm2_deduped.{suffix}"
                )
            )
        raw_vcf = self.tmp_dir.joinpath("sample-dnascope.vcf.gz")
        transfer_vcf = self.tmp_dir.joinpath("sample-dnascope_transfer.vcf.gz")
        nofilt_vcf = self.tmp_dir.joinpath("sample-dnascope_nofilt.vcf.gz")

        bwa_lc_dependencies: Set[Job] = set()
        haplotype_dependencies: Set[Job] = set()
        mm2_dependencies: Set[Job] = set()
        dnascope_bams: List[pathlib.Path] = []

        total_mem_gb = total_memory() / (1024.0**3)

        if self.r1_fastq:
            # KMC k-mer counting
            kmc_job = self.build_kmc_job(kmer_prefix, 0)  # run in background
            dag.add_job(kmc_job)
            haplotype_dependencies.add(kmc_job)

            # BWA alignment and extraction, one lane per NUMA node
            bwa_stage = self.bwa_extract_stage(ctx, bwa_bam, ext_fastq)
            lanes = bwa_stage.lane_paths()
            bwa_result = bwa_stage.add_to(dag)
            bwa_jobs = list(bwa_result.jobs)
            mm2_dependencies.update(bwa_jobs)
            bwa_lc_dependencies.update(bwa_jobs)
            # Run vg-haplotypes alongside bwa when both fit in memory
            vg_with_bwa = (
                total_mem_gb
                >= VG_HAPLOTYPES_MEM_GB + BWA_LANE_MEM_GB * len(bwa_jobs)
            )
            if not vg_with_bwa:
                haplotype_dependencies.update(bwa_jobs)
        else:
            lanes = [(bwa_bam, ext_fastq)]
            bwa_jobs = []
            vg_with_bwa = False
            # Paired reads are grouped by name before pgutil extract:
            # single-CRAM and UltimaPE
            collate = not self.single_end() and (
                self.single_cram or self.tech.upper() == ULTIMA_PE_PLATFORM
            )
            # Single-end reads in the single-CRAM flow: the secondary and
            # supplementary records bypass pgutil extract
            route_flagged = self.single_cram and self.single_end()
            # The single-CRAM flow calls on the reads that are not
            # realigned in place of the full input. The linear BAM holds
            # every input record of those reads, flagged ones included;
            # with single-end reads, the secondary and supplementary
            # records are in their own BAM.
            if not self.single_cram:
                dnascope_bams = copy.deepcopy(self.sample_input)
            elif route_flagged:
                dnascope_bams = [linear_bam, kept_flagged_bam]
            else:
                dnascope_bams = [linear_bam]
            # ReadWriter cannot write to /dev/stdout directly; pre-create a
            # symlink so the driver writes to a real path that resolves to
            # its stdout (the pipe to pgutil extract).
            rw_bam = self.tmp_dir.joinpath("extract-kmc-rw.bam")
            ln_job = Job(
                Pipeline(Command("ln", "-sf", "/dev/stdout", str(rw_bam))),
                "extract-kmc-symlink",
                1,
                task_name="read-extraction",
            )
            dag.add_job(ln_job)

            extract_kmc_job = Job(
                cmds.cmd_extract_kmc(
                    kmer_prefix,
                    ext_fastq,
                    self.sample_input,
                    ctx.reference,
                    bundle.joinpath(self.extract_model_name),
                    self.tmp_dir,
                    rw_bam,
                    threads=self.cores,
                    linear_bam=linear_bam if self.single_cram else None,
                    qname_suffix=None if self.single_cram else "-PG",
                    keep_flagged=self.single_cram,
                    collate=collate,
                    flagged_bam=flagged_bam if route_flagged else None,
                ),
                "extract-kmc",
                self.cores,
                task_name="read-extraction",
            )
            dag.add_job(extract_kmc_job, {ln_job})
            haplotype_dependencies.add(extract_kmc_job)
            if route_flagged:
                # Drop the secondary and supplementary records of the
                # extracted reads, whose realignment replaces them. These
                # light jobs reserve no threads, so they run alongside
                # vg haplotypes.
                stale_names = self.tmp_dir.joinpath("sample-flagged-stale.txt")
                stale_job = Job(
                    cmds.cmd_stale_flagged_names(
                        stale_names,
                        flagged_bam,
                        ext_fastq,
                        unzip=find_unzip(self.logger),
                    ),
                    "flagged-stale-names",
                    0,
                    task_name="read-extraction",
                )
                dag.add_job(stale_job, {extract_kmc_job})
                drop_stale_job = Job(
                    cmds.cmd_drop_stale_flagged(
                        kept_flagged_bam, flagged_bam, stale_names
                    ),
                    "flagged-drop-stale",
                    0,
                    task_name="read-extraction",
                )
                dag.add_job(drop_stale_job, {stale_job})

        # vg haplotypes - create a sample-specific pangenome
        # Alongside bwa, vg-haplotypes reserves no threads, as kmc does.
        # Otherwise the scheduler holds it until bwa releases its threads,
        # whatever its dependencies say.
        haplotypes_job = self.build_haplotypes_job(
            sample_pangenome,
            kmer_file,
            job_threads=0 if vg_with_bwa else self.cores,
        )
        dag.add_job(haplotypes_job, haplotype_dependencies)

        # Confirm the sampled pangenome kept its reference paths before
        # anything consumes it
        check_gbz_job = self.build_check_gbz_job(sample_pangenome)
        dag.add_job(check_gbz_job, {haplotypes_job})

        # convert the sample pangenome
        gfa_job = self.build_gfa_job(sample_gfa, sample_pangenome)
        fasta_job = self.build_fasta_job(sample_fasta, sample_pangenome)
        dag.add_job(gfa_job, {check_gbz_job})
        dag.add_job(fasta_job, {check_gbz_job})

        # Confirm the GFA carries the reference's rGFA tags, without which
        # `pgutil lift` leaves every read unmapped
        check_gfa_job = self.build_check_gfa_job(sample_gfa)
        dag.add_job(check_gfa_job, {gfa_job})

        # minimap2 alignment of the extracted fastq
        dnascope_dependencies: Set[Job] = set()
        if not self.r1_fastq and self.single_cram:
            # The extract job writes the linear BAM read downstream
            dnascope_dependencies.add(extract_kmc_job)
            if route_flagged:
                dnascope_dependencies.add(drop_stale_job)
        n_lanes = len(lanes)
        mm2_jobs: List[Job] = []
        mm2_bams: List[pathlib.Path] = []
        for j, (_, lane_fastq) in enumerate(lanes):
            lane_bam = mm2_bam if n_lanes == 1 else lane_path(mm2_bam, j)
            lane_job = self.build_minimap2_lift_job(
                lane_bam,
                lane_fastq,
                sample_fasta,
                sample_gfa,
                lane=j if n_lanes > 1 else None,
                n_lanes=n_lanes,
            )
            lane_deps = {bwa_jobs[j]} if n_lanes > 1 else mm2_dependencies
            dag.add_job(lane_job, lane_deps | {check_gfa_job, fasta_job})
            dnascope_dependencies.add(lane_job)
            mm2_jobs.append(lane_job)
            mm2_bams.append(lane_bam)

        # With fastq input, perform dedup and metrics
        sr_alignments: List[pathlib.Path] = []
        cnvscope_deps: Set[Job] = set()
        if self.r1_fastq:
            # Emit Dedup metrics for the primary short-read alignment so
            # they land in the metrics directory scanned by MultiQC.
            paths = MetricsPaths.from_output_vcf(ctx.output_vcf)
            dedup_metrics: Optional[pathlib.Path] = None
            if not self.skip_metrics:
                paths.ensure_dir(self.dry_run)
                dedup_metrics = paths.dedup_metrics

            if self.single_cram:
                # The bwa and lifted alignments hold disjoint reads, so one
                # LocusCollector/Dedup pass merges them into the output
                dedup = DedupStage(
                    ctx=ctx,
                    inputs=[bam for bam, _ in lanes] + mm2_bams,
                    output=out_aln,
                    score_file=self.tmp_dir.joinpath("sample-score.txt.gz"),
                    dedup_metrics=dedup_metrics,
                    read_filters=[self.mm2_left_align_filter()],
                ).add_to(dag, bwa_lc_dependencies | set(mm2_jobs))
                primary_aln = out_aln
                primary_dedup_job = dedup.dedup_job
                dnascope_bams.append(out_aln)
                dnascope_dependencies.add(primary_dedup_job)
            else:
                dnascope_bams.append(out_bwa_aln)
                dnascope_bams.append(out_mm2_aln)
                bwa_dedup = DedupStage(
                    ctx=ctx,
                    tag="bwa",
                    inputs=[bam for bam, _ in lanes],
                    output=out_bwa_aln,
                    score_file=self.tmp_dir.joinpath(
                        "sample-bwa-score.txt.gz"
                    ),
                    dedup_metrics=dedup_metrics,
                ).add_to(dag, bwa_lc_dependencies)
                primary_aln = out_bwa_aln
                primary_dedup_job = bwa_dedup.dedup_job
                dnascope_dependencies.add(primary_dedup_job)
                mm2_dedup = DedupStage(
                    ctx=ctx,
                    tag="mm2",
                    inputs=mm2_bams,
                    output=out_mm2_aln,
                    score_file=self.tmp_dir.joinpath(
                        "sample-mm2-score.txt.gz"
                    ),
                    read_filters=[self.mm2_left_align_filter()],
                ).add_to(dag, set(mm2_jobs))
                dnascope_dependencies.add(mm2_dedup.dedup_job)

            sr_alignments = [primary_aln]
            cnvscope_deps = {primary_dedup_job}

            if not self.skip_metrics:
                metrics_result = MetricsStage(
                    ctx=ctx,
                    inputs=[primary_aln],
                    algos=self.pangenome_metrics_algos(paths),
                    rehead_metrics=paths.wgs,
                ).add_to(dag, {primary_dedup_job})
                if not self.skip_multiqc:
                    multiqc_job = self.multiqc()
                    if multiqc_job:
                        dag.add_job(multiqc_job, metrics_result.terminal)
        else:
            dnascope_bams.extend(mm2_bams)
            sr_alignments = list(self.sample_input)

        # Stash the short-read alignments for the second DAG
        self.sr_alignments = sr_alignments

        # Estimate the sample ploidy and sex. The JSON output is always
        # written; `--sample_sex` takes precedence for the sex used by
        # the sex-aware callers.
        ploidy_result = PloidyStage(
            ctx=ctx,
            inputs=[self.sr_alignments[0]],
            reference_build=self.reference_build,
        ).add_to(dag, cnvscope_deps)
        self.ploidy_json = ploidy_result.ploidy_json

        # T1K HLA/KIR calling
        self.add_t1k(dag, ctx, self.sr_alignments, cnvscope_deps)

        # DNAscope calling with bwa and mm2 input
        sv_vcf = None
        if self.call_svs:
            sv_vcf = pathlib.Path(
                str(ctx.output_vcf).replace(".vcf.gz", "_sv.vcf.gz")
            )

        # The bundle's calling steps: small variants only
        flow = self.calling_flow()
        flow_files: Optional[FlowFiles] = None
        if flow is not None:
            flow_files = FlowFiles.for_run(flow, bundle, self.tmp_dir)
        read_filters: List[str] = []
        if self.tech.upper() == "ULTIMA":
            read_filters.append("UltimaReadFilter")
        if flow is not None:
            read_filters.extend(flow.read_filters)
        run_calling = not (self.skip_small_variants and not self.call_svs)

        # Single-CRAM flow with BAM/CRAM input, which is assumed to be
        # deduplicated already: ReadWriter merges the linear, flagged, and
        # lifted alignments into the output, left-aligning the lifted
        # reads' indels. The input's duplicate, QC-fail, supplementary, and
        # secondary records of the reads that are not realigned keep their
        # flags. It rides along
        # with the calling pass unless that pass is limited to the BED
        # intervals or filters reads the output keeps.
        readwriter_with_calling = False
        if self.single_cram and not self.r1_fastq:
            left_align = self.mm2_left_align_filter()
            if run_calling and self.bed is None and not read_filters:
                readwriter_with_calling = True
            else:
                readwriter_job = driver_job(
                    ctx,
                    [ReadWriter(out_aln)],
                    inputs=dnascope_bams,
                    read_filter=[left_align],
                    name="readwriter",
                    task_name="alignment",
                )
                dag.add_job(readwriter_job, dnascope_dependencies)
            read_filters = read_filters + [left_align]

        if not run_calling:
            return dag

        pcr_indel_model = dnascope_pcr_indel_model(
            self.pcr_free, self.pcr_indel_model
        )
        model = bundle.joinpath("dnascope.model")
        gfa_file = sample_gfa if self.call_svs else None

        algos: List[BaseAlgo] = []
        if not self.skip_small_variants:
            algos.append(
                DNAscope(
                    raw_vcf,
                    model=model,
                    pcr_indel_model=pcr_indel_model,
                    dbsnp=self.dbsnp,
                    emit_mode="gvcf" if self.gvcf else "variant",
                    gq_bands=self.gq_bands if self.gvcf else None,
                )
            )
            if flow is not None and flow_files is not None:
                algos.extend(flow_files.pass_algos(flow))
        if sv_vcf and gfa_file:
            algos.append(
                PangenomeSV(
                    sv_vcf,
                    gfa_file=gfa_file,
                    prefix=self.contig_prefix(),
                )
            )
        if readwriter_with_calling:
            algos.append(ReadWriter(out_aln))

        # A calling pass that reads the hap table waits for it
        hap_table: Optional[HapTableResult] = None
        call_env: Optional[Dict[str, str]] = None
        call_dependencies = set(dnascope_dependencies)
        if flow is not None and flow_files is not None:
            call_env = flow_files.env(flow)
            if self.tech.upper() == ULTIMA_PE_PLATFORM:
                call_env = with_read_tables(call_env)
            if flow.hap_table is not None and HAP_TABLE in flow.pass_names():
                hap_table = self.add_hap_table(
                    dag, ctx, flow, flow_files, sample_fasta, fasta_job
                )
                call_dependencies.update(hap_table.terminal)
        call = DNAscopeStage(
            ctx=ctx,
            algos=algos,
            inputs=dnascope_bams,
            interval=self.bed,
            read_filter=read_filters,
            env=call_env or None,
        ).add_to(dag, call_dependencies)

        if self.skip_small_variants:
            # SV calling only. CNV calling is sex-aware and runs in the
            # second DAG
            return dag

        if self.skip_model_apply and not self.pop_vcf:
            # Nothing post-processes the raw VCF
            return dag

        # When --gvcf is set, the model-apply / transfer outputs are
        # gVCFs; GVCFtyper produces the final VCF at ctx.output_vcf.
        small_variants_out = out_gvcf if self.gvcf else ctx.output_vcf
        snv_apply_vcf = self.tmp_dir.joinpath(
            "sample-snv_apply.g.vcf.gz"
            if self.gvcf
            else "sample-snv_apply.vcf.gz"
        )
        # No AD/DP update in the single-CRAM flow or with
        # --skip_model_apply; the last step writes the output directly
        update_depths = not self.single_cram and not self.skip_model_apply
        if not update_depths:
            snv_apply_vcf = small_variants_out

        # The bundle's hap table and post step, before DNAModelApply
        post: Optional[PostSpec] = None
        if flow is not None and flow_files is not None:
            if flow.hap_table is not None and hap_table is None:
                hap_table = self.add_hap_table(
                    dag, ctx, flow, flow_files, sample_fasta, fasta_job
                )
            if flow.post is not None:
                post_after: Set[Job] = set()
                if hap_table is not None and HAP_TABLE in flow.post_names():
                    post_after = hap_table.terminal
                post = PostSpec(
                    script=flow_files.member(flow.post.script),
                    args=flow_files.post_args(flow),
                    entry=flow.post.entry,
                    out_vcf=(
                        nofilt_vcf
                        if not self.skip_model_apply
                        else snv_apply_vcf
                    ),
                    interval=self.bed,
                    after=frozenset(post_after),
                )

        # Transfer annotations from the pop_vcf, then apply the model
        transfer: Optional[TransferSpec] = None
        if self.pop_vcf:
            transfer = TransferSpec(
                config=TransferConfig.from_pipeline(self),
                out_vcf=(
                    transfer_vcf
                    if not self.skip_model_apply or post is not None
                    else snv_apply_vcf
                ),
            )
        apply_spec: Optional[ApplySpec] = None
        if not self.skip_model_apply:
            apply_spec = ApplySpec(model=model, output=snv_apply_vcf)
        transfer_apply = TransferApplyStage(
            ctx=ctx,
            raw_vcf=raw_vcf,
            transfer=transfer,
            post=post,
            apply=apply_spec,
        ).add_to(dag, call.terminal)

        small_variants_jobs: Set[Job] = set(transfer_apply.terminal)
        if update_depths:
            ad_update_job = self.build_count_ad_update_job(
                small_variants_out, snv_apply_vcf
            )
            dag.add_job(ad_update_job, transfer_apply.terminal)
            small_variants_jobs = {ad_update_job}

        # Genotype the gVCF to also produce a regular VCF at output_vcf
        if self.gvcf:
            GVCFtyperStage(
                ctx=ctx,
                gvcf=out_gvcf,
                output=ctx.output_vcf,
                interval=self.bed,
                dbsnp=self.dbsnp,
            ).add_to(dag, small_variants_jobs)

        # CNV calling is sex-aware and runs in the second DAG

        return dag

    def calling_flow(self) -> Optional[CallingFlow]:
        """The bundle's calling steps for this run"""
        if self.skip_small_variants:
            return None
        return bundle_calling_flow(self.bundle_flow, self.tech, hap_table=True)

    def add_hap_table(
        self,
        dag: DAG,
        ctx: StageContext,
        flow: CallingFlow,
        flow_files: FlowFiles,
        sample_fasta: pathlib.Path,
        fasta_job: Job,
    ) -> HapTableResult:
        """Add the hap-length table jobs"""
        step = self.required(flow.hap_table, "hap_table")
        index = PrimaryIndexStage(
            ctx=ctx,
            fai_data=self.fai_data,
            prefix=self.tmp_dir.joinpath("primary"),
        ).add_to(dag)
        rg = self.fastq_readgroup or self.bam_readgroups[0]
        return HapTableStage(
            ctx=ctx,
            script=flow_files.member(step.script),
            haplotypes=sample_fasta,
            index=index.index,
            sample=rg.get("SM", "sample"),
            fai_data=self.fai_data,
            haps_bam=self.tmp_dir.joinpath("haps.bam"),
            table=flow_files[HAP_TABLE],
            slice_entry=step.slice_entry,
            table_entry=step.table_entry,
        ).add_to(dag, {fasta_job} | index.terminal)

    def bwa_extract_stage(
        self,
        ctx: StageContext,
        sample_bam: pathlib.Path,
        sample_fastq: pathlib.Path,
    ) -> BwaExtractStage:
        """The bwa alignment and read extraction stage.

        The bwa alignment reuses the input readgroup ID with a `-bwa`
        suffix, so it stays distinct from the lifted alignment's.
        """
        bundle = self.required(self.model_bundle, "model_bundle")

        rg = copy.deepcopy(self.fastq_readgroup)
        rg["ID"] = rg["ID"] + "-bwa"
        return BwaExtractStage(
            ctx=ctx,
            output_bam=sample_bam,
            output_fastq=sample_fastq,
            r1_fastq=self.r1_fastq,
            r2_fastq=self.r2_fastq,
            readgroup=(
                "@RG\\t" + "\\t".join([f"{x[0]}:{x[1]}" for x in rg.items()])
            ),
            extract_model=bundle.joinpath(self.extract_model_name),
            bwa_model=bundle.joinpath("bwa.model"),
            unzip=find_unzip(self.logger),
            numa_nodes=self.numa_nodes,
            bwa_k=PANGENOME_BWA_K,
            qname_suffix=None if self.single_cram else "-PG",
        )

    def build_haplotypes_job(
        self,
        output_gbz: pathlib.Path,
        kmer_file: pathlib.Path,
        job_threads: Optional[int] = None,
    ) -> Job:
        """Build vg haplotypes job"""
        hapl_file = self.required(self.hapl, "hapl")
        gbz_file = self.required(self.gbz, "gbz")

        haplotypes_job = Job(
            cmds.cmd_vg_haplotypes(
                output_gbz,
                kmer_file,
                hapl_file,
                gbz_file,
                threads=self.cores,
                xargs=[
                    "--include-reference",
                    "--diploid-sampling",
                    "--set-reference",
                    self.ref_name(),
                ],
            ),
            "vg-haplotypes",
            self.cores if job_threads is None else job_threads,
            task_name="pangenome",
        )
        return haplotypes_job

    def build_gfa_job(
        self, output_gfa: pathlib.Path, input_gbz: pathlib.Path
    ) -> Job:
        """Build vg convert to GFA job"""
        gfa_job = Job(
            cmds.cmd_vg_convert_gfa(
                output_gfa,
                input_gbz,
                threads=self.cores,
                reference_name=self.ref_name(),
            ),
            "vg-convert-gfa",
            0,
            task_name="pangenome",
        )
        return gfa_job

    def build_fasta_job(
        self, output_fasta: pathlib.Path, input_gbz: pathlib.Path
    ) -> Job:
        """Build vg paths to FASTA job"""
        fasta_job = Job(
            cmds.cmd_vg_paths_fasta(
                output_fasta,
                input_gbz,
            ),
            "vg-paths-fasta",
            0,
            task_name="pangenome",
        )
        return fasta_job

    def build_minimap2_lift_job(
        self,
        mm2_bam: pathlib.Path,
        ext_fastq: pathlib.Path,
        sample_fasta: pathlib.Path,
        sample_gfa: pathlib.Path,
        lane: Optional[int] = None,
        n_lanes: int = 1,
    ) -> Job:
        """Build minimap2 alignment with pgutil lift job; with ``lane`` it is
        that NUMA lane's share, pinned to its node"""
        threads = max(1, int(self.cores / n_lanes))
        bundle = self.required(self.model_bundle, "model_bundle")
        reference = self.required(self.reference, "reference")

        rg2 = copy.deepcopy(self.input_readgroup())
        rg2["ID"] = self.mm2_rgid()
        # The single-CRAM flow marks the lifted alignments with LR:2
        rg2["LR"] = "2" if self.single_cram else "1"

        mm2_model: Union[str, pathlib.Path] = bundle.joinpath("minimap2.model")
        mm2_job = Job(
            cmds.cmd_minimap2_lift(
                mm2_bam,
                sample_fasta,
                ext_fastq,
                sample_gfa,
                reference,
                "@RG\\t" + "\\t".join([f"{x[0]}:{x[1]}" for x in rg2.items()]),
                mm2_model,
                threads=threads,
                lift_prefix=self.contig_prefix(),
                numa=self.numa_nodes[lane] if lane is not None else None,
            ),
            "mm2-lift" if lane is None else f"mm2-lift-{lane}",
            threads,
            resources={f"node{lane}": 1} if lane is not None else None,
            task_name="pangenome-alignment",
        )
        return mm2_job

    def single_end(self) -> bool:
        """Does the model bundle's platform have single-end reads?"""
        return self.tech.upper() in SINGLE_END_PLATFORMS

    def input_readgroup(self) -> Dict[str, str]:
        """The readgroup of the fastq input, else of the first BAM/CRAM"""
        return (
            self.fastq_readgroup
            if self.fastq_readgroup
            else self.bam_readgroups[0]
        )

    def mm2_rgid(self) -> str:
        """The readgroup ID of the lifted minimap2 alignments"""
        return self.input_readgroup()["ID"] + "-mm2"

    def mm2_left_align_filter(self) -> str:
        """Left-align the indels of the lifted minimap2 alignments"""
        return f"IndelLeftAlignReadTransform,rgid={self.mm2_rgid()}"

    def build_count_ad_update_job(
        self,
        out_vcf: pathlib.Path,
        in_vcf: pathlib.Path,
    ) -> Job:
        """Update the AD/DP of the joint pileup.

        Reads that are present in both the bwa and the mm2 alignment are
        counted twice, so FORMAT/AD, FORMAT/DP and INFO/DP are inflated.
        The script picks FORMAT/SAD or FORMAT/LAD per sample and derives
        the updated depths from that choice.
        """
        sad_lad_update = pathlib.Path(
            str(files("sentieon_cli.scripts").joinpath("sad_lad_update.py"))
        )
        return Job(
            cmds.cmd_pyexec_sad_lad_update(
                out_vcf,
                in_vcf,
                sad_lad_update,
                self.cores,
            ),
            "sad-lad-update",
            self.cores,
            task_name="ad-update",
        )

    def build_second_dag(self) -> Optional[DAG]:
        """Build the second DAG for sex-aware downstream tools"""
        if not self._needs_second_dag():
            return None

        assert self.ploidy_json is not None
        self.get_sex(self.ploidy_json)

        self.logger.info("Building the second pangenome DAG")
        dag = DAG()
        ctx = self.stage_context()

        # CNV calling with CNVscope, using the sample sex
        if self._cnv_in_second_dag():
            self.add_pangenome_cnv(
                dag,
                ctx,
                self.output_path("_sv.vcf.gz"),
                self.sr_alignments,
                interval=self.bed,
            )

        if self.sr_alignments:
            self.add_expansion(dag, ctx, self.sr_alignments[0])

            # SegDup calling consumes the small-variant VCF and the
            # inferred sex. segdup-caller's default `main.min_map_qual`
            # of 45 is too strict for Ultima and AXELIOS alignments.
            self.add_segdup(
                dag,
                ctx,
                self.sr_alignments[0],
                overrides=(
                    ["main.min_map_qual=30"]
                    if self.tech.upper() in (ULTIMA_PLATFORM, AXELIOS_PLATFORM)
                    else ()
                ),
            )

        return dag
