"""
UltimaPE model bundle support
"""

import logging
import os
import pathlib
import sys
from typing import Dict, Optional

import packaging.version

from ..driver import RepeatModel
from .calling_flow import CallingFlow, HapTableStep, PassAlgo, PostStep
from .hap_table import (  # noqa: F401
    HAPLEN_CONTIG,
    NON_PRIMARY_CONTIG,
    HapTableResult,
    HapTableStage,
    PrimaryIndexResult,
    PrimaryIndexStage,
    haplen_intervals,
    primary_contigs,
)

ULTIMA_PLATFORM = "ULTIMA"
ULTIMA_PE_PLATFORM = "ULTIMAPE"
# Ultima platforms, single-end and paired-end
ULTIMA_PLATFORMS = (ULTIMA_PLATFORM, ULTIMA_PE_PLATFORM)
# Roche AXELIOS
AXELIOS_PLATFORM = "AXELIOS"
# Platforms with single-end reads
SINGLE_END_PLATFORMS = (ULTIMA_PLATFORM, AXELIOS_PLATFORM)

ULTIMA_PE_MIN_VERSIONS = {
    "sentieon driver": packaging.version.Version("202503.05.rc4"),
}

ULTIMA_PE_READ_FILTER = "UltimaReadFilter,remove_t0_tp=0,keep_oq=true"

ULTIMA_PE_BUNDLE_MEMBERS = (
    "dnascope.model",
    "read_tables.tsv",
    "ultima.model",
)

# The script with the hap-table entries and the post step
ULTIMA_PE_SCRIPT = "ultima.model"

# Where the calling pass looks for the read-model tables
TABLES_ENV = "HMGL_TABLES"
# User read-model tables, in place of the bundle's
READ_TABLES_ENV = "ULTIMA_READ_TABLES"

def validate_ultima_pe(
    logger: logging.Logger,
    *,
    bed: Optional[pathlib.Path],
) -> None:
    """Check the run's inputs for an UltimaPE bundle.

    The bundle's members and the tool versions are checked with its
    calling flow.
    """
    if bed is None:
        logger.warning(
            "A BED file is recommended with an UltimaPE model bundle. "
            "Without one, the repeat model also counts the alt and decoy "
            "contigs."
        )
    tables = os.environ.get(READ_TABLES_ENV)
    if tables:
        if not os.path.isfile(tables):
            logger.error("%s is not a file: %s", READ_TABLES_ENV, tables)
            sys.exit(2)
        logger.info("Using the read-model tables in %s", tables)
    if os.environ.get("HMGL_TABLES"):
        logger.warning(
            "HMGL_TABLES is ignored; set %s to use other read-model tables.",
            READ_TABLES_ENV,
        )


def ultima_pe_repeat_model(output: pathlib.Path) -> RepeatModel:
    """RepeatModel for the UltimaPE DNAscope pass"""
    return RepeatModel(
        output,
        min_map_qual=1,
        min_group_count=5000,
        read_flag_mask="drop=supplementary",
        repeat_extension=5,
        max_repeat_unit_size=2,
        min_repeat_count=6,
    )


def ultima_pe_env(bundle: pathlib.Path) -> Dict[str, str]:
    """Environment for the DNAscope pass of a released UltimaPE bundle"""
    return with_read_tables({TABLES_ENV: str(bundle)})


def with_read_tables(env: Dict[str, str]) -> Dict[str, str]:
    """``env`` with the user's read-model tables in place of the bundle's"""
    tables = os.environ.get(READ_TABLES_ENV)
    if not tables or TABLES_ENV not in env:
        return env
    return {**env, TABLES_ENV: os.path.abspath(tables)}


def ultima_pe_flow(*, hap_table: bool) -> CallingFlow:
    """The calling steps of a released UltimaPE bundle, which declares none.

    ``hap_table`` adds the hap-length table, for the pipelines that sample
    the haplotypes from a pangenome.
    """
    # The arguments between `--algo RepeatModel` and the output
    repeat_model = ultima_pe_repeat_model(pathlib.Path("output"))
    repeat_args = repeat_model.build_cmd()[2:-1]
    post_args = ["--repeat-model", "{repeat_model}"]
    if hap_table:
        post_args.extend(["--hap-table", "{hap_table}"])
    post_args.extend(["--lambda", "2"])
    return CallingFlow(
        read_filters=(ULTIMA_PE_READ_FILTER,),
        env={TABLES_ENV: "{bundle}"},
        algos=(
            PassAlgo(
                name="repeat_model",
                algo=RepeatModel.name,
                args=tuple(repeat_args),
                file="sample-repeat.model",
            ),
        ),
        hap_table=HapTableStep(script=ULTIMA_PE_SCRIPT) if hap_table else None,
        post=PostStep(script=ULTIMA_PE_SCRIPT, args=tuple(post_args)),
        members=ULTIMA_PE_BUNDLE_MEMBERS,
        min_versions=dict(ULTIMA_PE_MIN_VERSIONS),
    )


def bundle_calling_flow(
    declared: Optional[CallingFlow], platform: str, *, hap_table: bool
) -> Optional[CallingFlow]:
    """The calling steps of a bundle.

    They are the ones its ``bundle_info.json`` declares. A released UltimaPE
    bundle declares none, and gets `ultima_pe_flow`.
    """
    if declared is not None:
        return declared
    if platform.upper() == ULTIMA_PE_PLATFORM:
        return ultima_pe_flow(hap_table=hap_table)
    return None
