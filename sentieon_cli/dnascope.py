"""
DNAscope alignment and variant calling
"""

import argparse
import copy
import itertools
import json
import os
import pathlib
import shutil
import sys
from typing import Any, Dict, List, Optional, Set

import packaging.version

from .archive import ar_load
from .dag import DAG
from .driver import (
    BaseAlgo,
    DNAscope,
    SVSolver,
)
from .job import Job
from .pipeline import BasePipeline
from .shard import Shard, determine_shards_from_fai, parse_fai, vcf_contigs
from .stages.alignment import (
    BWA_FASTQ_MIN_VERSIONS,
    BWA_REALIGN_MIN_VERSIONS,
    AlignResult,
    BwaFastqStage,
    BwaRealignStage,
    find_unzip,
)
from .stages.base import StageContext, driver_job, rm_job
from .stages.calling_flow import (
    CallingFlow,
    FlowFiles,
    check_calling_flow,
    load_calling_flow,
)
from .stages.preprocessing import (
    ShortReadPreprocessingStage,
    SrPreprocessingResult,
)
from .stages.small_variants import (
    ApplySpec,
    DEFAULT_GQ_BANDS,
    DNAscopeStage,
    GQ_BANDS_PARAM,
    GVCFtyperStage,
    PCR_INDEL_MODEL_PARAM,
    PostSpec,
    TransferApplyStage,
    TransferSpec,
    dnascope_pcr_indel_model,
)
from .stages.transfer import TransferConfig
from .stages.ultima_pe import (
    ULTIMA_PE_PLATFORM,
    ULTIMA_PLATFORMS,
    bundle_calling_flow,
    validate_ultima_pe,
    with_read_tables,
)
from .util import (
    default_pcr_free,
    library_preloaded,
    parse_rg_line,
    path_arg,
    require_versions,
    set_bwt_max_mem,
    split_alignment,
    total_memory,
    vcf_id,
)

VARIANTS_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202308"),
}

TRANSFER_MIN_VERSIONS = {
    "bcftools": packaging.version.Version("1.22"),
}


class DNAscopePipeline(BasePipeline):
    """The DNAscope pipeline"""

    params = copy.deepcopy(BasePipeline.params)
    params.update(
        {
            "model_bundle": {
                "flags": ["-m", "--model_bundle"],
                "help": "The model bundle file.",
                "required": True,
                "type": path_arg(exists=True, is_file=True),
            },
            "r1_fastq": {
                "nargs": "*",
                "help": "Sample R1 fastq files.",
                "type": path_arg(exists=True, is_file=True),
            },
            "r2_fastq": {
                "nargs": "*",
                "help": "Sample R2 fastq files.",
                "type": path_arg(exists=True, is_file=True),
            },
            "readgroups": {
                "nargs": "*",
                "help": "Readgroup information for the fastq files.",
            },
            "sample_input": {
                "flags": ["-i", "--sample_input"],
                "nargs": "*",
                "help": "sample BAM or CRAM file.",
                "type": path_arg(exists=True, is_file=True),
            },
            "align": {
                "help": (
                    "Align the reads in the input uBAM/uCRAM file to the "
                    "reference genome. Assumes paired reads are collated in "
                    "the input file."
                ),
                "action": "store_true",
            },
            "assay": {
                "help": "The type of assay, WGS or WES.",
                "choices": ["WGS", "WES"],
                "default": "WGS",
            },
            "bam_format": {
                "help": (
                    "Use the BAM format instead of CRAM for output aligned "
                    "files."
                ),
                "action": "store_true",
            },
            "bed": {
                "flags": ["-b", "--bed"],
                "help": (
                    "Region BED file. Supplying this file will limit variant "
                    "calling to the intervals inside the BED file."
                ),
                "type": path_arg(exists=True, is_file=True),
            },
            "collate_align": {
                "help": (
                    "Collate and align the reads in the input BAM/CRAM file "
                    "to the reference genome. Suitable for coordinate-sorted "
                    "BAM/CRAM input."
                ),
                "action": "store_true",
            },
            "consensus": {
                "help": "Generate consensus reads during dedup",
                "action": "store_true",
            },
            "dbsnp": {
                "flags": ["-d", "--dbsnp"],
                "help": (
                    "dbSNP vcf file Supplying this file will annotate "
                    "variants with their dbSNP refSNP ID numbers."
                ),
                "type": path_arg(exists=True, is_file=True),
            },
            "duplicate_marking": {
                "help": (
                    "Options for duplicate marking. (default 'none' when "
                    "calling directly from BAM/CRAM input without "
                    "--consensus, otherwise 'markdup')"
                ),
                "choices": ["markdup", "rmdup", "none"],
            },
            "gvcf": {
                "flags": ["-g", "--gvcf"],
                "help": (
                    "Generate a gVCF output file along with the VCF."
                    " (default generates only the VCF)"
                ),
                "action": "store_true",
            },
            "gq_bands": GQ_BANDS_PARAM,
            "input_ref": {
                "help": (
                    "A reference FASTA used to decode the input alignment "
                    "files. Defaults to the `--reference` FASTA. Supply it "
                    "when the input was written against a different "
                    "reference."
                ),
                "type": path_arg(exists=True, is_file=True),
            },
            "interval_padding": {
                "help": "Amount to pad all intervals.",
                "type": int,
            },
            "pcr_free": {
                "help": (
                    "Use arguments for PCR-free data processing. Set "
                    "automatically with Ultima model bundles."
                ),
                "action": "store_true",
            },
            "pop_vcf": {
                "flags": ["--pop_vcf"],
                "help": (
                    "A VCF containing annotations for use with DNAModelApply."
                ),
                "type": path_arg(exists=True, is_file=True),
            },
            "skip_metrics": {
                "help": "Skip all metrics collection and multiQC",
                "action": "store_true",
            },
            "skip_multiqc": {
                "help": "Skip multiQC report generation",
                "action": "store_true",
            },
            "skip_small_variants": {
                "help": "Skip small variant (SNV/indel) calling",
                "action": "store_true",
            },
            "skip_svs": {
                "help": "Skip SV calling",
                "action": "store_true",
            },
            "bwa_args": {
                # "help": "Extra arguments for sentieon bwa",
                "help": argparse.SUPPRESS,
                "default": "",
            },
            "bwa_k": {
                # "help": "The '-K' argument in bwa",
                "help": argparse.SUPPRESS,
                "default": 100000000,
            },
            "bwt_max_mem": {
                # Manually set `bwt_max_mem`
                "help": argparse.SUPPRESS,
            },
            "no_ramdisk": {
                # Do not use /dev/shm, even on high memory machines
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "no_split_alignment": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "pcr_indel_model": PCR_INDEL_MODEL_PARAM,
            "skip_pop_vcf_id_check": {
                "help": argparse.SUPPRESS,
                "action": "store_true",
            },
            "util_sort_args": {
                # "help": "Extra arguments for sentieon util sort",
                "help": argparse.SUPPRESS,
                "default": "",
            },
        }
    )

    def __init__(self) -> None:
        super().__init__()
        self.sample_input: List[pathlib.Path] = []
        self.r1_fastq: List[pathlib.Path] = []
        self.r2_fastq: List[pathlib.Path] = []
        self.readgroups: List[str] = []
        self.model_bundle: Optional[pathlib.Path] = None
        self.dbsnp: Optional[pathlib.Path] = None
        self.bed: Optional[pathlib.Path] = None
        self.interval_padding: Optional[int] = None
        self.pcr_free = False
        self.pcr_indel_model: Optional[str] = None
        self.pop_vcf: Optional[pathlib.Path] = None
        self.gvcf = False
        self.gq_bands = DEFAULT_GQ_BANDS
        self.duplicate_marking: Optional[str] = None
        self.assay = "WGS"
        self.consensus = False
        self.skip_small_variants = False
        # The calling steps the bundle declares, if any
        self.bundle_flow: Optional[CallingFlow] = None
        self.skip_svs = False
        self.skip_metrics = False
        self.skip_multiqc = False
        self.align = False
        self.collate_align = False
        self.input_ref: Optional[pathlib.Path] = None
        self.bam_format = False
        self.bwa_args = ""
        self.bwa_k = 100000000
        self.util_sort_args = ""
        self.bwt_max_mem: Optional[str] = None
        self.no_ramdisk = False
        self.no_split_alignment = False
        self.skip_pop_vcf_id_check = False
        # The annotation transfer's inputs, set by `validate` when a
        # `--pop_vcf` is supplied
        self.fai_data: Dict[str, Dict[str, int]] = {}
        self.pop_vcf_contigs: Dict[str, Optional[int]] = {}
        self.shards: List[Shard] = []
        # The bundle's sequencing platform, upper-cased, set by
        # `validate_bundle` from its `platform` or `shortReadPlatform`
        self.tech = ""

    def validate(self) -> None:
        self.required(self.output_vcf, "output_vcf")

        # validate
        if not self.sample_input and not (self.r1_fastq and self.readgroups):
            self.logger.error(
                "Please supply either the `--sample_input` or `--r1_fastq` "
                "and `--readgroups` arguments"
            )
            sys.exit(2)
        self.resolve_duplicate_marking()
        self.validate_output_vcf()
        self.skip_multiqc = True if self.skip_metrics else self.skip_multiqc

        if not library_preloaded("libjemalloc.so"):
            self.logger.warning(
                "jemalloc is recommended, but is not preloaded. See "
                "https://support.sentieon.com/appnotes/jemalloc/"
            )

        if self.bed is None:
            if self.assay == "WES":
                self.logger.warning(
                    "A BED file is recommended with WES assays to restrict "
                    "variant calling to target regions."
                )
            else:
                self.logger.info(
                    "A BED file is recommended to avoid variant calling "
                    "across decoy and unplaced contigs."
                )

        if len(self.r1_fastq) != len(self.readgroups):
            self.logger.error(
                "The number of readgroups does not equal the number of fastq "
                "files"
            )
            sys.exit(2)

        for rg in self.readgroups:
            try:
                parse_rg_line(rg.replace(r"\t", "\t"))
            except ValueError as e:
                self.logger.error("Invalid --readgroups value '%s': %s", rg, e)
                sys.exit(2)

        if self.r1_fastq or self.align or self.collate_align:
            self.validate_bwa_index()

        if self.pop_vcf:
            self.fai_data = parse_fai(
                pathlib.Path(str(self.reference) + ".fai")
            )
            self.pop_vcf_contigs = vcf_contigs(self.pop_vcf)
            self.logger.debug("VCF contigs are: %s", self.pop_vcf_contigs)
            self.shards = determine_shards_from_fai(
                self.fai_data, 10 * 1000 * 1000
            )
        self.validate_bundle()

    def resolve_duplicate_marking(self) -> None:
        """Choose the duplicate marking default for the run's inputs"""
        if self.duplicate_marking is not None:
            return
        if self.r1_fastq or self.align or self.collate_align or self.consensus:
            self.duplicate_marking = "markdup"
            return
        self.duplicate_marking = "none"
        self.logger.info(
            "Skipping duplicate marking of the input BAM/CRAM files. Use "
            "`--duplicate_marking markdup` to mark duplicates."
        )

    def validate_bundle(self) -> None:
        """Read the bundle's platform and check the `--pop_vcf` against it"""
        bundle = self.required(self.model_bundle, "model_bundle")
        bundle_info_bytes = ar_load(str(bundle) + "/bundle_info.json")
        if isinstance(bundle_info_bytes, list):
            bundle_info_bytes = b"{}"
        bundle_info = json.loads(bundle_info_bytes.decode())
        # Bundles name the platform `platform` or, like the hybrid and
        # pangenome bundles, `shortReadPlatform`
        self.tech = (
            bundle_info.get("platform")
            or bundle_info.get("shortReadPlatform")
            or ""
        ).upper()
        self.bundle_flow = load_calling_flow(self.logger, bundle_info)
        if self.tech == ULTIMA_PE_PLATFORM:
            self.validate_ultima_pe_bundle(bundle_info)
        self.validate_calling_flow(bundle)
        self.pcr_free = default_pcr_free(
            self.logger,
            self.tech,
            pcr_free=self.pcr_free,
            pcr_indel_model=self.pcr_indel_model,
            skip_small_variants=self.skip_small_variants,
            pcr_free_platforms=ULTIMA_PLATFORMS,
        )
        bundle_vcf_id = bundle_info.get("SentieonVcfID")

        if not bundle_vcf_id:
            if self.pop_vcf:
                self.logger.error(
                    "The model bundle does not require a population VCF. "
                    "Please use this model bundle without the `--pop_vcf` "
                    "argument."
                )
                sys.exit(2)
            return

        if not self.pop_vcf:
            self.logger.error(
                "The model bundle requires a population VCF. Please supply "
                "the `--pop_vcf` argument."
            )
            sys.exit(2)
        if self.skip_pop_vcf_id_check:
            return
        pop_vcf_id = vcf_id(self.pop_vcf)
        if pop_vcf_id != bundle_vcf_id:
            self.logger.error(
                "The population VCF provided does not match the population "
                "VCF required by the model bundle. Expected: %s, Found: %s",
                bundle_vcf_id,
                pop_vcf_id,
            )
            sys.exit(2)

    def validate_ultima_pe_bundle(self, bundle_info: Dict[str, Any]) -> None:
        """Check that an UltimaPE model bundle is for this pipeline"""
        if bundle_info.get("pipeline") != "DNAscope":
            self.logger.error("The model bundle is for a different pipeline.")
            sys.exit(2)

    def calling_flow(self) -> Optional[CallingFlow]:
        """The bundle's calling steps for this run"""
        if self.skip_small_variants:
            return None
        return bundle_calling_flow(
            self.bundle_flow, self.tech, hap_table=False
        )

    def validate_calling_flow(self, bundle: pathlib.Path) -> None:
        """Check the bundle and the run against the bundle's calling steps"""
        flow = self.calling_flow()
        if flow is not None:
            # This pipeline samples no haplotypes to build a hap table from
            check_calling_flow(
                self.logger, flow, ar_load(str(bundle)), haplotypes=False
            )
        if self.tech == ULTIMA_PE_PLATFORM and not self.skip_small_variants:
            validate_ultima_pe(self.logger, bed=self.bed)
        if flow is not None:
            require_versions(
                flow.min_versions, skip=self.skip_version_check
            )

    def configure(self) -> None:
        self.configure_alignment()

    def configure_alignment(self) -> None:
        self.numa_nodes: List[str] = []
        n_alignment_jobs = 1
        if not self.no_split_alignment:
            self.numa_nodes = split_alignment(self.cores)
        n_alignment_jobs = max(1, len(self.numa_nodes))

        total_input_size = 0
        shm_ok = False
        if not self.no_ramdisk:
            total_input_size = self.total_input_size()
            shm_ok = self.check_shm(total_input_size, n_alignment_jobs)
            if shm_ok:
                os.environ["SENTIEON_TMPDIR"] = "/dev/shm"

        set_bwt_max_mem(
            total_input_size if shm_ok else 0,
            n_alignment_jobs,
            override=self.bwt_max_mem,
        )

    def total_input_size(self) -> int:
        """Find the total size of all inputs"""
        total_input_size = sum([x.stat().st_size for x in self.sample_input])
        for r1, r2 in itertools.zip_longest(self.r1_fastq, self.r2_fastq):
            for fq in (r1, r2):
                if isinstance(fq, pathlib.Path):
                    total_input_size += fq.stat().st_size
        return total_input_size

    def check_shm(self, total_input_size: int, n_alignment_jobs) -> bool:
        """Check if /dev/shm can be used for temporary files"""
        try:
            shm_free = shutil.disk_usage("/dev/shm").free
        except Exception:
            return False
        total_mem = total_memory()

        if (
            shm_free > total_input_size * 2.3
            and total_mem > total_input_size + 60 * 1024**3 * n_alignment_jobs
        ):
            self.logger.debug("Using /dev/shm for temporary files")
            return True
        return False

    def build_dag(self) -> DAG:
        """Build the DAG for the pipeline"""
        self.logger.info("Building the DAG")
        dag = DAG()
        ctx = self.stage_context()

        # Alignment
        align_jobs: Set[Job] = set()
        sample_input = copy.deepcopy(self.sample_input)
        bam_cleanup: List[pathlib.Path] = []
        if self.align or self.collate_align:
            aln_result = self.add_sr_input_alignment(dag, ctx)
            sample_input = aln_result.outputs
            align_jobs = set(aln_result.jobs)
            bam_cleanup = aln_result.cleanup_paths
        fq_result = self.add_sr_fastq_alignment(dag, ctx)
        align_fastq_jobs = set(fq_result.jobs)
        sample_input += fq_result.outputs

        # Dedup and metrics
        preprocessing = self.add_sr_preprocessing(
            dag, ctx, sample_input, align_jobs.union(align_fastq_jobs)
        )
        deduped = preprocessing.deduped
        dedup_job = preprocessing.dedup_job
        # An alignment has cleanup paths only when it is an intermediate,
        # which is exactly when duplicate marking -- and so `dedup_job` --
        # follows it
        if dedup_job:
            if bam_cleanup:
                dag.add_job(rm_job(bam_cleanup, "rm-bam-aln"), {dedup_job})
            if fq_result.cleanup_paths:
                dag.add_job(
                    rm_job(fq_result.cleanup_paths, "rm-fq-aln"),
                    {dedup_job},
                )

        # Small variants
        if not self.skip_small_variants:
            call_dependencies: Set[Job] = set()
            if dedup_job:
                call_dependencies.add(dedup_job)
            else:
                call_dependencies.update(align_jobs)
                call_dependencies.update(align_fastq_jobs)
            self.add_small_variant_calling(
                dag, ctx, deduped, call_dependencies
            )

        # Multiqc
        if not self.skip_multiqc:
            multiqc_job = self.multiqc()
            if multiqc_job:
                dag.add_job(multiqc_job, set(preprocessing.qc_jobs))
        return dag

    def add_sr_input_alignment(
        self, dag: DAG, ctx: StageContext
    ) -> AlignResult:
        """Align input BAM/CRAM/uBAM/uCRAM files with bwa"""
        bundle = self.required(self.model_bundle, "model_bundle")

        require_versions(
            BWA_REALIGN_MIN_VERSIONS, skip=self.skip_version_check
        )

        return BwaRealignStage(
            ctx=ctx,
            inputs=self.sample_input,
            model_bundle=bundle,
            bam_format=self.bam_format,
            duplicate_marking=self.required(
                self.duplicate_marking, "duplicate_marking"
            ),
            input_ref=self.input_ref,
            collate=self.collate_align,
            bwa_args=self.bwa_args,
            bwa_k=str(self.bwa_k),
            util_sort_args=self.util_sort_args,
        ).add_to(dag)

    def add_sr_fastq_alignment(
        self, dag: DAG, ctx: StageContext
    ) -> AlignResult:
        """Align fastq files to the reference genome using bwa"""
        bundle = self.required(self.model_bundle, "model_bundle")

        if not self.r1_fastq and not self.readgroups:
            return AlignResult(
                jobs=[], terminal=set(), outputs=[], cleanup_paths=[]
            )

        require_versions(BWA_FASTQ_MIN_VERSIONS, skip=self.skip_version_check)

        return BwaFastqStage(
            ctx=ctx,
            r1_fastq=self.r1_fastq,
            r2_fastq=self.r2_fastq,
            readgroups=self.readgroups,
            model_bundle=bundle,
            numa_nodes=self.numa_nodes,
            bam_format=self.bam_format,
            duplicate_marking=self.required(
                self.duplicate_marking, "duplicate_marking"
            ),
            unzip=find_unzip(self.logger),
            bwa_args=self.bwa_args,
            bwa_k=str(self.bwa_k),
            util_sort_args=self.util_sort_args,
        ).add_to(dag)

    def add_sr_preprocessing(
        self,
        dag: DAG,
        ctx: StageContext,
        sample_input: List[pathlib.Path],
        upstream: Set[Job],
    ) -> SrPreprocessingResult:
        """Mark duplicates and collect metrics from the short reads"""
        return ShortReadPreprocessingStage(
            ctx=ctx,
            inputs=sample_input,
            duplicate_marking=self.required(
                self.duplicate_marking, "duplicate_marking"
            ),
            consensus=self.consensus,
            skip_metrics=self.skip_metrics,
            assay=self.assay,
            bed=self.bed,
            bam_format=self.bam_format,
        ).add_to(dag, upstream)

    def add_small_variant_calling(
        self,
        dag: DAG,
        ctx: StageContext,
        deduped: List[pathlib.Path],
        upstream: Set[Job],
    ) -> None:
        """Call SNVs, indels, and SVs using DNAscope"""
        bundle = self.required(self.model_bundle, "model_bundle")

        require_versions(VARIANTS_MIN_VERSIONS, skip=self.skip_version_check)
        if self.pop_vcf:
            require_versions(
                TRANSFER_MIN_VERSIONS, skip=self.skip_version_check
            )

        out_gvcf = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", ".g.vcf.gz")
        )
        out_svs_tmp = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", "_svs_tmp.vcf.gz")
        )
        out_svs = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", "_svs.vcf.gz")
        )
        # The bundle's calling steps
        flow = self.calling_flow()
        flow_files: Optional[FlowFiles] = None
        call_env: Optional[Dict[str, str]] = None
        read_filters: List[str] = []
        if self.tech == "ULTIMA":
            read_filters.append("UltimaReadFilter")
        if flow is not None:
            flow_files = FlowFiles.for_run(flow, bundle, ctx.tmp_dir)
            call_env = flow_files.env(flow)
            if self.tech == ULTIMA_PE_PLATFORM:
                call_env = with_read_tables(call_env)
            read_filters.extend(flow.read_filters)
        pcr_indel_model = dnascope_pcr_indel_model(
            self.pcr_free, self.pcr_indel_model
        )
        model = bundle.joinpath("dnascope.model")

        # Call variants with DNAscope
        emit_mode = "variant"
        gq_bands: Optional[str] = None
        ds_out = ctx.output_vcf
        tmp_vcf = pathlib.Path(
            str(ctx.output_vcf).replace(".vcf.gz", "_tmp.vcf.gz")
        )
        if self.gvcf:
            emit_mode = "gvcf"
            gq_bands = self.gq_bands
            ds_out = out_gvcf
            tmp_vcf = pathlib.Path(
                str(ctx.output_vcf).replace(".vcf.gz", "_tmp.g.vcf.gz")
            )

        algos: List[BaseAlgo] = [
            DNAscope(
                tmp_vcf,
                dbsnp=self.dbsnp,
                emit_mode=emit_mode,
                pcr_indel_model=pcr_indel_model,
                model=model,
                gq_bands=gq_bands,
            )
        ]
        if flow is not None and flow_files is not None:
            algos.extend(flow_files.pass_algos(flow))
        if not self.skip_svs:
            algos.append(
                DNAscope(
                    out_svs_tmp,
                    dbsnp=self.dbsnp,
                    var_type="BND",
                )
            )
        call = DNAscopeStage(
            ctx=ctx,
            algos=algos,
            inputs=deduped,
            interval=self.bed,
            interval_padding=self.interval_padding,
            read_filter=read_filters,
            env=call_env or None,
        ).add_to(dag, upstream)

        # Transfer annotations from the pop_vcf, then genotype and filter
        # with DNAModelApply
        transfer: Optional[TransferSpec] = None
        if self.pop_vcf:
            transfer_vcf = ctx.tmp_dir.joinpath(
                "sample-dnascope_transfer.g.vcf.gz"
                if self.gvcf
                else "sample-dnascope_transfer.vcf.gz"
            )
            transfer = TransferSpec(
                config=TransferConfig.from_pipeline(self),
                out_vcf=transfer_vcf,
            )
        # The bundle's post step, before DNAModelApply
        post: Optional[PostSpec] = None
        if flow is not None and flow_files is not None and flow.post:
            post = PostSpec(
                script=flow_files.member(flow.post.script),
                args=flow_files.post_args(flow),
                entry=flow.post.entry,
                out_vcf=ctx.tmp_dir.joinpath("sample-dnascope_nofilt.vcf.gz"),
                interval=self.bed,
                interval_padding=self.interval_padding,
            )
        transfer_apply = TransferApplyStage(
            ctx=ctx,
            raw_vcf=tmp_vcf,
            transfer=transfer,
            post=post,
            apply=ApplySpec(model=model, output=ds_out),
        ).add_to(dag, call.terminal)

        # Remove the tmp_vcf
        dag.add_job(
            rm_job([tmp_vcf, str(tmp_vcf) + ".tbi"], "rm-tmp-vcf"),
            transfer_apply.terminal,
        )

        # Genotype gVCFs
        if self.gvcf:
            GVCFtyperStage(
                ctx=ctx,
                gvcf=out_gvcf,
                output=ctx.output_vcf,
                interval=self.bed,
                dbsnp=self.dbsnp,
            ).add_to(dag, transfer_apply.terminal)

        # Call SVs
        if not self.skip_svs:
            svsolver_job = driver_job(
                ctx,
                [SVSolver(output=out_svs, vcf=out_svs_tmp)],
                interval=self.bed,
                threads=1,
                name="svsolver",
                task_name="sv-calling",
            )
            dag.add_job(svsolver_job, call.terminal)
            dag.add_job(
                rm_job([out_svs_tmp, str(out_svs_tmp) + ".tbi"], "rm-tmp-sv"),
                {svsolver_job},
            )
