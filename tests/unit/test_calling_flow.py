"""
Unit tests for the calling steps a model bundle declares
"""

import dataclasses
import json
import os
import pathlib
import re
import sys
from typing import Any, Dict, List, Optional

import packaging.version
import pytest

sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
)

import test_ultima_pe as up  # noqa: E402

from sentieon_cli import util  # noqa: E402
from sentieon_cli.driver import RawAlgo  # noqa: E402
from sentieon_cli.stages.calling_flow import (  # noqa: E402
    CallingFlow,
    CallingFlowError,
    FlowFiles,
    HapTableStep,
    PassAlgo,
    PostStep,
)
from sentieon_cli.stages.ultima_pe import (  # noqa: E402
    bundle_calling_flow,
    ultima_pe_flow,
)
from tests.utils.test_helpers import write_bundle  # noqa: E402

# What a released UltimaPE bundle gets, written as a bundle would declare it
ULTIMA_PE_CALLING: Dict[str, Any] = {
    "minVersions": {"sentieon driver": "202503.05.rc4"},
    "members": ["dnascope.model", "read_tables.tsv"],
    "readFilters": ["UltimaReadFilter,remove_t0_tp=0,keep_oq=true"],
    "env": {"HMGL_TABLES": "{bundle}"},
    "algos": [
        {
            "name": "repeat_model",
            "algo": "RepeatModel",
            "args": [
                "--min_map_qual",
                "1",
                "--min_group_count",
                "5000",
                "--read_flag_mask",
                "drop=supplementary",
                "--repeat_extension",
                "5",
                "--max_repeat_unit_size",
                "2",
                "--min_repeat_count",
                "6",
            ],
            "file": "sample-repeat.model",
        }
    ],
    "hapTable": {"script": "ultima.model"},
    "post": {
        "script": "ultima.model",
        "args": [
            "--repeat-model",
            "{repeat_model}",
            "--hap-table",
            "{hap_table}",
            "--lambda",
            "2",
        ],
    },
}

# A paired-end bundle with a calibration algo, a hap table and a post step
ILLUMINA_CALLING: Dict[str, Any] = {
    "algos": [
        {
            "name": "str_model",
            "algo": "Lua",
            "args": ["{bundle}/fit.lua", "{output}", "min_depth=10"],
            "file": "sample-str.tsv",
        }
    ],
    "hapTable": {"script": "post.lua"},
    "post": {
        "script": "post.lua",
        "args": ["--str-model", "{str_model}", "--hap-table", "{hap_table}"],
    },
}
# STR_GOP: the library's STR model is fitted in the calling pass by one entry
# of a bundle script; its default entry then annotates the VCF
STR_GOP_CALLING: Dict[str, Any] = {
    "algos": [
        {
            "name": "str_model",
            "algo": "Lua",
            "args": ["-e", "calibrate", "{bundle}/post_annot.model"],
        }
    ],
    "post": {
        "script": "post_annot.model",
        "args": ["--str-model", "{str_model}"],
    },
}
# Hap cut and STR_GOP from one script: its entries fit the STR model in the
# calling pass and build the hap table, and its default entry writes the
# fields of both
HAP_STR_CALLING: Dict[str, Any] = {
    **STR_GOP_CALLING,
    "hapTable": {"script": "post_annot.model"},
    "post": {
        "script": "post_annot.model",
        "args": ["--str-model", "{str_model}", "--hap-table", "{hap_table}"],
    },
}
# The algo of the calling pass that STR_GOP_CALLING asks for
CALIBRATE = "--algo Lua -e calibrate {b}/post_annot.model {t}/sample-str_model"

ILLUMINA_MEMBERS = [
    "dnascope.model",
    "extract.model",
    "minimap2.model",
    "bwa.model",
    "post.lua",
    "fit.lua",
]


def write_flow_bundle(
    path: pathlib.Path,
    calling: Optional[Dict[str, Any]],
    members: List[str],
    pipeline: str = "Sentieon pangenome",
    platform: str = "Illumina",
    bundle_version: Optional[str] = "2.0",
) -> None:
    """A bundle whose bundle_info.json declares `calling`"""
    info: Dict[str, Any] = {
        "minScriptVersion": "2.0.1",
        "pipeline": pipeline,
        "platform": platform,
        "SentieonVcfID": up.VCF_ID,
    }
    if bundle_version:
        info["bundleVersion"] = bundle_version
    if calling is not None:
        info["calling"] = calling
    write_bundle(
        path,
        {
            "bundle_info.json": json.dumps(info).encode(),
            **{m: b"" for m in members},
        },
    )


@pytest.fixture(autouse=True)
def no_tables_env(monkeypatch):
    """The caller's table variables stay out of the tests"""
    monkeypatch.delenv("ULTIMA_READ_TABLES", raising=False)
    monkeypatch.delenv("HMGL_TABLES", raising=False)


@pytest.fixture
def files(tmp_path):
    """The inputs of a run"""
    ref = tmp_path / "reference.fa"
    ref.touch()
    pathlib.Path(str(ref) + ".fai").write_text(
        "".join(f"{c}\t{n}\t0\t60\t61\n" for c, n in up.FAI.items())
    )
    bam = tmp_path / "sample.bam"
    bam.touch()
    pop_vcf = tmp_path / "pop.vcf.gz"
    up.write_pop_vcf(pop_vcf)
    bed = tmp_path / "calls.bed"
    bed.write_text("chr1\t0\t1000\n")
    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    return {
        "ref": ref,
        "bam": bam,
        "bundle": tmp_path / "model.bundle",
        "pop_vcf": pop_vcf,
        "bed": bed,
        "tmp": tmp_dir,
        "out": tmp_path / "output.vcf.gz",
    }


def pangenome(
    files,
    calling,
    members,
    platform="Illumina",
    bundle_version="2.0",
    **overrides,
):
    """A validated dry-run pangenome pipeline over a bundle with `calling`"""
    pipeline = up.pangenome_pipeline(files, **overrides)
    write_flow_bundle(
        files["bundle"],
        calling,
        members,
        platform=platform,
        bundle_version=bundle_version,
    )
    pipeline.validate_bundle()
    return pipeline


def illumina_fastq(files, calling, members=None, **overrides):
    """The single-CRAM flow over paired fastq files"""
    return pangenome(
        files,
        calling,
        ILLUMINA_MEMBERS if members is None else members,
        sample_input=[],
        r1_fastq=[files["tmp"] / "r1.fq.gz"],
        r2_fastq=[files["tmp"] / "r2.fq.gz"],
        fastq_readgroup={"ID": "rg2", "SM": "sample2"},
        skip_metrics=True,
        skip_multiqc=True,
        bed=None,
        pcr_free=False,
        **overrides,
    )


def linear(files, calling, members, platform="Illumina", **overrides):
    """A dry-run DNAscope pipeline over a bundle with `calling`"""
    write_flow_bundle(
        files["bundle"],
        calling,
        members,
        pipeline="DNAscope",
        platform=platform,
        bundle_version=None,
    )
    return up.linear_pipeline(files, **overrides)


# The transfer stage's scratch directory, new in every build
TRANSFER_TMP = re.compile(r"/tmp[a-z0-9_]{8}/")


def commands(dag) -> Dict[str, List[str]]:
    """Every job's command, by job name"""
    out: Dict[str, List[str]] = {}
    for job in up.all_jobs(dag):
        cmd = TRANSFER_TMP.sub("/TRANSFER_TMP/", str(job.shell))
        out.setdefault(job.name, []).append(cmd)
    return {name: sorted(cmds) for name, cmds in out.items()}


def edges(dag) -> Dict[str, List[str]]:
    """Every job's dependencies, by job name"""
    return {job.name: up.dep_names(dag, job) for job in up.all_jobs(dag)}


# --- Reading the bundle's declaration -------------------------------------


class TestParse:
    def test_no_calling_key(self):
        assert CallingFlow.from_bundle_info({"platform": "Illumina"}) is None

    def test_an_empty_object_asks_for_nothing(self):
        flow = CallingFlow.from_bundle_info({"calling": {}})
        assert flow == CallingFlow()
        assert flow is not None and flow.required_members() == []

    def test_every_key(self):
        flow = CallingFlow.from_json(ULTIMA_PE_CALLING)

        assert flow.read_filters == (
            "UltimaReadFilter,remove_t0_tp=0,keep_oq=true",
        )
        assert flow.env == {"HMGL_TABLES": "{bundle}"}
        (algo,) = flow.algos
        assert (algo.name, algo.algo) == ("repeat_model", "RepeatModel")
        assert algo.args[:2] == ("--min_map_qual", "1")
        assert algo.file_name == "sample-repeat.model"
        assert flow.hap_table == HapTableStep(script="ultima.model")
        assert flow.post == PostStep(
            script="ultima.model",
            args=(
                "--repeat-model",
                "{repeat_model}",
                "--hap-table",
                "{hap_table}",
                "--lambda",
                "2",
            ),
        )
        assert flow.min_versions == {
            "sentieon driver": packaging.version.Version("202503.05.rc4")
        }

    def test_the_declared_ultima_pe_flow_is_the_released_one(self):
        # The scripts are members without being listed
        released = dataclasses.replace(
            ultima_pe_flow(hap_table=True),
            members=("dnascope.model", "read_tables.tsv"),
        )
        assert CallingFlow.from_json(ULTIMA_PE_CALLING) == released

    def test_an_algo_file_defaults_to_its_name(self):
        flow = CallingFlow.from_json(
            {"algos": [{"name": "counts", "algo": "Lua"}]}
        )
        assert flow.algos[0].file_name == "sample-counts"

    def test_a_post_entry(self):
        flow = CallingFlow.from_json(
            {"post": {"script": "post.lua", "entry": "annotate"}}
        )
        assert flow.post == PostStep(script="post.lua", entry="annotate")

    @pytest.mark.parametrize(
        "calling,message",
        [
            ([], "calling is not an object"),
            ({"postCalling": {}}, "'postCalling'"),
            ({"post": {"script": "p.lua", "threads": 4}}, "'threads'"),
            ({"hapTable": {"script": "p.lua", "x": 1}}, "'x'"),
            ({"algos": [{"name": "a", "algo": "Lua", "x": 1}]}, "'x'"),
            ({"post": {}}, "post.script is not a string"),
            ({"post": {"script": "../p.lua"}}, "post.script is not a file"),
            ({"post": {"script": "{bundle}"}}, "post.script is not a file"),
            ({"post": {"script": "p.lua", "args": "x"}}, "post.args is not"),
            ({"post": {"script": "p.lua", "args": [1]}}, "post.args[0]"),
            ({"readFilters": "x"}, "readFilters is not a list"),
            ({"env": {"A": 1}}, "env.A is not a string"),
            ({"algos": {}}, "algos is not a list"),
            ({"algos": [{"algo": "Lua"}]}, "algos[0].name is not a string"),
            ({"algos": [{"name": "a"}]}, "algos[0].algo is not a string"),
            (
                {"algos": [{"name": "a", "algo": "Lua", "file": "x/y"}]},
                "algos[0].file is not a file name",
            ),
            ({"members": ["a/b"]}, "members is not a file name"),
            ({"minVersions": {"sentieon driver": "new"}}, "not a version"),
        ],
    )
    def test_what_is_not_understood_is_refused(self, calling, message):
        with pytest.raises(CallingFlowError) as excinfo:
            CallingFlow.from_json(calling)
        assert message in str(excinfo.value)


class TestNames:
    """Placeholders name files the step can read"""

    @staticmethod
    def algo(name="a", *args) -> PassAlgo:
        return PassAlgo(name=name, algo="Lua", args=args)

    @pytest.mark.parametrize("name", ["bundle", "hap_table", "output"])
    def test_reserved_algo_names(self, name):
        with pytest.raises(CallingFlowError, match="reserved"):
            CallingFlow(algos=(self.algo(name),))

    @pytest.mark.parametrize("name", ["", "a-b", "1a", "a b", "a.b"])
    def test_invalid_algo_names(self, name):
        with pytest.raises(CallingFlowError, match="not a valid algo name"):
            CallingFlow(algos=(self.algo(name),))

    def test_repeated_algo_names(self):
        with pytest.raises(CallingFlowError, match="more than one algo"):
            CallingFlow(algos=(self.algo("a"), self.algo("a")))

    def test_an_unknown_name(self):
        with pytest.raises(CallingFlowError) as excinfo:
            CallingFlow(post=PostStep(script="p.lua", args=("{table}",)))
        assert "post uses {table}" in str(excinfo.value)

    def test_the_hap_table_must_be_asked_for(self):
        with pytest.raises(CallingFlowError) as excinfo:
            CallingFlow(post=PostStep(script="p.lua", args=("{hap_table}",)))
        assert "hapTable is not set" in str(excinfo.value)

    def test_an_unused_hap_table_is_refused(self):
        with pytest.raises(CallingFlowError, match="no step uses"):
            CallingFlow(hap_table=HapTableStep(script="p.lua"))

    def test_the_pass_cannot_read_what_it_writes(self):
        with pytest.raises(CallingFlowError) as excinfo:
            CallingFlow(algos=(self.algo("a"),), env={"A_FILE": "{a}"})
        assert "env uses {a}" in str(excinfo.value)
        with pytest.raises(CallingFlowError) as excinfo:
            CallingFlow(algos=(self.algo("a"), self.algo("b", "{a}")))
        assert "algo 'b' uses {a}" in str(excinfo.value)

    def test_only_an_algo_has_an_output(self):
        with pytest.raises(CallingFlowError, match="only an algo"):
            CallingFlow(post=PostStep(script="p.lua", args=("{output}",)))

    def test_the_pass_and_the_post_step_can_read_the_hap_table(self):
        flow = CallingFlow(
            env={"HAP_TABLE": "{hap_table}"},
            hap_table=HapTableStep(script="p.lua"),
            post=PostStep(script="p.lua", args=("{hap_table}",)),
        )
        assert flow.pass_names() == {"hap_table"}
        assert flow.post_names() == {"hap_table"}


class TestRequiredMembers:
    def test_scripts_named_members_and_bundle_paths(self):
        flow = CallingFlow.from_json(
            {
                "members": ["tables.tsv"],
                "env": {"TABLES": "{bundle}/tables.tsv"},
                "algos": [
                    {
                        "name": "a",
                        "algo": "Lua",
                        "args": ["{bundle}/count.lua", "{output}"],
                    }
                ],
                "hapTable": {"script": "hap.lua"},
                "post": {
                    "script": "post.lua",
                    "args": ["--model={bundle}/extra.model", "{hap_table}"],
                },
            }
        )
        assert flow.required_members() == [
            "tables.tsv",
            "hap.lua",
            "post.lua",
            "count.lua",
            "extra.model",
        ]
        assert flow.missing_members(["post.lua", "hap.lua", "other"]) == [
            "tables.tsv",
            "count.lua",
            "extra.model",
        ]

    def test_the_released_ultima_pe_members(self):
        assert ultima_pe_flow(hap_table=True).required_members() == [
            "dnascope.model",
            "read_tables.tsv",
            "ultima.model",
        ]


class TestFlowFiles:
    def test_paths_and_commands(self, tmp_path):
        flow = CallingFlow.from_json(ILLUMINA_CALLING)
        bundle, tmp = tmp_path / "m.bundle", tmp_path / "tmp"
        flow_files = FlowFiles.for_run(flow, bundle, tmp)

        assert flow_files["hap_table"] == tmp / "haplen.tsv.gz"
        assert flow_files["str_model"] == tmp / "sample-str.tsv"
        assert flow_files.member("post.lua") == bundle / "post.lua"
        (algo,) = flow_files.pass_algos(flow)
        assert isinstance(algo, RawAlgo)
        assert algo.build_cmd() == [
            "--algo",
            "Lua",
            f"{bundle}/fit.lua",
            f"{tmp}/sample-str.tsv",
            "min_depth=10",
        ]
        assert flow_files.post_args(flow) == (
            "--str-model",
            f"{tmp}/sample-str.tsv",
            "--hap-table",
            f"{tmp}/haplen.tsv.gz",
        )

    def test_the_output_is_the_last_argument_by_default(self, tmp_path):
        flow = CallingFlow(
            algos=(PassAlgo(name="counts", algo="Count", args=("--x", "1")),)
        )
        (algo,) = FlowFiles.for_run(flow, tmp_path, tmp_path).pass_algos(flow)
        assert algo.build_cmd() == [
            "--algo",
            "Count",
            "--x",
            "1",
            f"{tmp_path}/sample-counts",
        ]

    def test_env(self, tmp_path):
        flow = CallingFlow(
            env={"A": "{bundle}/a.tsv", "B": "plain", "C": "{hap_table}"},
            hap_table=HapTableStep(script="p.lua"),
        )
        assert FlowFiles.for_run(flow, tmp_path / "b", tmp_path).env(flow) == {
            "A": f"{tmp_path}/b/a.tsv",
            "B": "plain",
            "C": f"{tmp_path}/haplen.tsv.gz",
        }


class TestReleasedOrDeclared:
    def test_a_declared_flow_wins(self):
        declared = CallingFlow(read_filters=("X",))
        for platform in ("UltimaPE", "Illumina"):
            flow = bundle_calling_flow(declared, platform, hap_table=True)
            assert flow is declared

    @pytest.mark.parametrize("platform", ["UltimaPE", "ULTIMAPE", "ultimape"])
    def test_a_released_ultima_pe_bundle(self, platform):
        flow = bundle_calling_flow(None, platform, hap_table=True)
        assert flow == ultima_pe_flow(hap_table=True)
        linear_flow = bundle_calling_flow(None, platform, hap_table=False)
        assert linear_flow is not None and linear_flow.hap_table is None
        assert linear_flow.post is not None
        assert "{hap_table}" not in linear_flow.post.args

    @pytest.mark.parametrize("platform", ["Ultima", "Illumina", ""])
    def test_other_platforms_declare_or_have_none(self, platform):
        assert bundle_calling_flow(None, platform, hap_table=True) is None


# --- An UltimaPE bundle that declares its steps ---------------------------


class TestDeclaredUltimaPe:
    """The released bundle's steps, declared, give the released DAG"""

    def test_pangenome(self, files):
        released = up.pangenome_pipeline(files)
        released.validate_bundle()
        expected = released.build_dag()

        # The released bundle has no bundleVersion
        declared = pangenome(
            files,
            ULTIMA_PE_CALLING,
            up.PANGENOME_MEMBERS,
            platform="UltimaPE",
            bundle_version=None,
        )
        assert declared.bundle_flow is not None
        dag = declared.build_dag()

        assert commands(dag) == commands(expected)
        assert edges(dag) == edges(expected)

    def test_linear(self, files):
        up.write_ultima_pe_bundle(files["bundle"])
        expected = up.build(up.linear_pipeline(files))

        calling = {
            k: v for k, v in ULTIMA_PE_CALLING.items() if k != "hapTable"
        }
        calling["post"] = {
            "script": "ultima.model",
            "args": ["--repeat-model", "{repeat_model}", "--lambda", "2"],
        }
        pipeline = linear(files, calling, up.MEMBERS, platform="UltimaPE")
        dag = up.build(pipeline)

        assert pipeline.bundle_flow is not None
        assert commands(dag) == commands(expected)
        assert edges(dag) == edges(expected)

    def test_new_steps_replace_the_released_ones(self, files):
        calling = {
            "readFilters": ["UltimaReadFilter,keep_oq=true"],
            "post": {"script": "post2.lua", "args": ["--mode", "b"]},
        }
        members = ["dnascope.model", "extract.model", "minimap2.model"]
        dag = pangenome(
            files, calling, members + ["post2.lua"], platform="UltimaPE"
        ).build_dag()

        b, t = files["bundle"], files["tmp"]
        call = str(up.job_named(dag, "dnascope").shell)
        assert call.startswith("sentieon driver ")
        assert "--read_filter UltimaReadFilter,keep_oq=true " in call
        assert "RepeatModel" not in call
        assert "haplen" not in [job.name for job in up.all_jobs(dag)]
        assert str(up.job_named(dag, "post-lua").shell) == (
            f"sentieon driver --reference {files['ref']} --thread_count 2 "
            f"--interval {files['bed']} --algo Lua {b}/post2.lua --mode b "
            f"{t}/sample-dnascope_transfer.vcf.gz "
            f"{t}/sample-dnascope_nofilt.vcf.gz"
        )

    def test_user_read_tables_replace_the_bundles(self, files, monkeypatch):
        tables = files["tmp"].parent / "my_tables.tsv"
        tables.touch()
        monkeypatch.setenv("ULTIMA_READ_TABLES", str(tables))
        dag = pangenome(
            files,
            ULTIMA_PE_CALLING,
            up.PANGENOME_MEMBERS,
            platform="UltimaPE",
        ).build_dag()
        assert str(up.job_named(dag, "dnascope").shell).startswith(
            f"env HMGL_TABLES={tables} sentieon driver "
        )

    def test_the_bundle_can_move_its_tables(self, files):
        calling = {
            **ULTIMA_PE_CALLING,
            "env": {"HMGL_TABLES": "{bundle}/tables_v2.tsv"},
        }
        dag = pangenome(
            files,
            calling,
            up.PANGENOME_MEMBERS + ["tables_v2.tsv"],
            platform="UltimaPE",
        ).build_dag()
        assert str(up.job_named(dag, "dnascope").shell).startswith(
            f"env HMGL_TABLES={files['bundle']}/tables_v2.tsv "
            f"sentieon driver "
        )

    def test_user_read_tables_are_for_ultima_pe_only(
        self, files, monkeypatch
    ):
        tables = files["tmp"].parent / "my_tables.tsv"
        tables.touch()
        monkeypatch.setenv("ULTIMA_READ_TABLES", str(tables))
        calling = {"env": {"HMGL_TABLES": "{bundle}"}}
        dag = illumina_fastq(files, calling).build_dag()
        assert str(up.job_named(dag, "dnascope").shell).startswith(
            f"env HMGL_TABLES={files['bundle']} sentieon driver "
        )


# --- A paired-end pangenome bundle ----------------------------------------


class TestPangenomeFlow:
    """A hap table, a calibration algo and a post step, single-CRAM flow"""

    def test_calling_pass(self, files):
        pipeline = illumina_fastq(files, ILLUMINA_CALLING)
        assert pipeline.single_cram
        dag = pipeline.build_dag()

        b, t = files["bundle"], files["tmp"]
        aln = str(files["out"])[:-7] + "_deduped.cram"
        call = up.job_named(dag, "dnascope")
        assert str(call.shell) == (
            f"sentieon driver --input {aln} --reference {files['ref']} "
            f"--thread_count 2 --algo DNAscope --emit_mode variant "
            f"--model {b}/dnascope.model --pcr_indel_model CONSERVATIVE "
            f"{t}/sample-dnascope.vcf.gz --algo Lua {b}/fit.lua "
            f"{t}/sample-str.tsv min_depth=10"
        )
        # The post step reads the table, so the calling pass does not wait
        assert up.dep_names(dag, call) == ["dedup", "mm2-lift"]

    def test_hap_table_and_post(self, files):
        dag = illumina_fastq(files, ILLUMINA_CALLING).build_dag()

        b, t, ref = files["bundle"], files["tmp"], files["ref"]
        assert str(up.job_named(dag, "haps-bam").shell).startswith(
            f"sentieon driver --passthru --algo Lua -e hapslice "
            f"{b}/post.lua {t}/sample-hap.fa - | sentieon minimap2 "
        )
        assert str(up.job_named(dag, "haplen").shell) == (
            f"sentieon driver --input {t}/haps.bam --reference {ref} "
            f"--thread_count 2 --interval {t}/haplen.bed --algo Lua "
            f"-e haplen {b}/post.lua {t}/haplen.tsv.gz"
        )
        post = up.job_named(dag, "post-lua")
        assert str(post.shell) == (
            f"sentieon driver --reference {ref} --thread_count 2 "
            f"--algo Lua {b}/post.lua --str-model {t}/sample-str.tsv "
            f"--hap-table {t}/haplen.tsv.gz "
            f"{t}/sample-dnascope_transfer.vcf.gz "
            f"{t}/sample-dnascope_nofilt.vcf.gz"
        )
        assert up.dep_names(dag, post) == ["haplen", "merge-trim-concat"]
        apply_job = up.job_named(dag, "model-apply")
        assert str(apply_job.shell) == (
            f"sentieon driver --reference {ref} --thread_count 2 "
            f"--algo DNAModelApply --model {b}/dnascope.model "
            f"--vcf {t}/sample-dnascope_nofilt.vcf.gz {files['out']}"
        )
        assert up.dep_names(dag, apply_job) == ["post-lua"]

    def test_a_calling_pass_that_reads_the_hap_table_waits_for_it(self, files):
        calling = {
            "env": {"HAP_TABLE": "{hap_table}"},
            "hapTable": {"script": "post.lua"},
        }
        dag = illumina_fastq(files, calling).build_dag()

        t = files["tmp"]
        call = up.job_named(dag, "dnascope")
        assert str(call.shell).startswith(
            f"env HAP_TABLE={t}/haplen.tsv.gz sentieon driver "
        )
        assert up.dep_names(dag, call) == ["dedup", "haplen", "mm2-lift"]
        names = [job.name for job in up.all_jobs(dag)]
        assert names.count("haplen") == 1
        assert "post-lua" not in names
        assert up.dep_names(dag, up.job_named(dag, "model-apply")) == [
            "merge-trim-concat"
        ]

    def test_a_table_read_by_the_pass_and_the_post_step(self, files):
        calling = {
            "env": {"HAP_TABLE": "{hap_table}"},
            "hapTable": {"script": "post.lua"},
            "post": {"script": "post.lua", "args": ["{hap_table}"]},
        }
        dag = illumina_fastq(files, calling).build_dag()

        assert [job.name for job in up.all_jobs(dag)].count("haplen") == 1
        assert "haplen" in up.dep_names(dag, up.job_named(dag, "dnascope"))
        assert up.dep_names(dag, up.job_named(dag, "post-lua")) == [
            "haplen",
            "merge-trim-concat",
        ]

    def test_bam_input(self, files):
        dag = pangenome(
            files, ILLUMINA_CALLING, ILLUMINA_MEMBERS, bed=None
        ).build_dag()

        call = str(up.job_named(dag, "dnascope").shell)
        assert f"--algo Lua {files['bundle']}/fit.lua " in call
        # The algos of the bundle come before the alignment output
        assert call.index("--algo Lua") < call.index("--algo ReadWriter")
        assert up.dep_names(dag, up.job_named(dag, "post-lua")) == [
            "haplen",
            "merge-trim-concat",
        ]

    def test_skip_model_apply(self, files):
        dag = illumina_fastq(
            files, ILLUMINA_CALLING, skip_model_apply=True
        ).build_dag()

        assert "model-apply" not in [job.name for job in up.all_jobs(dag)]
        assert str(up.job_named(dag, "post-lua").shell).endswith(
            f"{files['tmp']}/sample-dnascope_transfer.vcf.gz {files['out']}"
        )

    def test_skip_small_variants_has_no_steps(self, files):
        pipeline = up.pangenome_pipeline(
            files, skip_small_variants=True, call_svs=True
        )
        # No member of the steps is needed either
        write_flow_bundle(
            files["bundle"],
            ILLUMINA_CALLING,
            ["extract.model", "minimap2.model"],
        )
        pipeline.validate_bundle()
        pipeline.logger.error.assert_not_called()
        dag = pipeline.build_dag()

        names = [job.name for job in up.all_jobs(dag)]
        assert "haplen" not in names and "post-lua" not in names
        assert "--algo Lua" not in str(up.job_named(dag, "dnascope").shell)

    def test_a_bundle_without_steps_is_unchanged(self, files):
        dag = illumina_fastq(files, None).build_dag()

        names = [job.name for job in up.all_jobs(dag)]
        for name in ("post-lua", "haplen", "haps-bam", "primary-index"):
            assert name not in names
        call = str(up.job_named(dag, "dnascope").shell)
        assert call.startswith("sentieon driver ")
        assert call.endswith("sample-dnascope.vcf.gz")


class TestStrGop:
    """A model fitted in the calling pass, and a post step that reads it"""

    MEMBERS = [
        "dnascope.model",
        "extract.model",
        "minimap2.model",
        "bwa.model",
        "post_annot.model",
    ]

    def build(self, files):
        return illumina_fastq(
            files, STR_GOP_CALLING, self.MEMBERS
        ).build_dag()

    def test_the_model_is_fitted_in_the_calling_pass(self, files):
        dag = self.build(files)

        b, t = files["bundle"], files["tmp"]
        aln = str(files["out"])[:-7] + "_deduped.cram"
        assert str(up.job_named(dag, "dnascope").shell) == (
            f"sentieon driver --input {aln} --reference {files['ref']} "
            f"--thread_count 2 --algo DNAscope --emit_mode variant "
            f"--model {b}/dnascope.model --pcr_indel_model CONSERVATIVE "
            f"{t}/sample-dnascope.vcf.gz {CALIBRATE.format(b=b, t=t)}"
        )

    def test_the_post_step_annotates_before_model_apply(self, files):
        dag = self.build(files)

        b, t, ref = files["bundle"], files["tmp"], files["ref"]
        post = up.job_named(dag, "post-lua")
        assert str(post.shell) == (
            f"sentieon driver --reference {ref} --thread_count 2 "
            f"--algo Lua {b}/post_annot.model "
            f"--str-model {t}/sample-str_model "
            f"{t}/sample-dnascope_transfer.vcf.gz "
            f"{t}/sample-dnascope_nofilt.vcf.gz"
        )
        assert up.dep_names(dag, post) == ["merge-trim-concat"]
        apply_job = up.job_named(dag, "model-apply")
        assert f"--vcf {t}/sample-dnascope_nofilt.vcf.gz " in str(
            apply_job.shell
        )
        assert up.dep_names(dag, apply_job) == ["post-lua"]

    def test_no_hap_table_is_built(self, files):
        names = [job.name for job in up.all_jobs(self.build(files))]
        for name in ("haplen", "haps-bam", "primary-index"):
            assert name not in names


class TestHapCutAndStrGop:
    """The same script also builds the hap table and reads it"""

    def build(self, files):
        return illumina_fastq(
            files, HAP_STR_CALLING, TestStrGop.MEMBERS
        ).build_dag()

    def test_the_model_is_fitted_in_the_calling_pass(self, files):
        dag = self.build(files)

        call = up.job_named(dag, "dnascope")
        assert str(call.shell).endswith(
            f"{files['tmp']}/sample-dnascope.vcf.gz "
            + CALIBRATE.format(b=files["bundle"], t=files["tmp"])
        )
        # The calling pass does not wait for the table
        assert "haplen" not in up.dep_names(dag, call)

    def test_the_table_is_built_by_the_script(self, files):
        dag = self.build(files)

        b = files["bundle"]
        assert str(up.job_named(dag, "haps-bam").shell).startswith(
            f"sentieon driver --passthru --algo Lua -e hapslice "
            f"{b}/post_annot.model "
        )
        assert (
            f" --algo Lua -e haplen {b}/post_annot.model "
            f"{files['tmp']}/haplen.tsv.gz"
        ) in str(up.job_named(dag, "haplen").shell)

    def test_the_post_step_reads_the_model_and_the_table(self, files):
        dag = self.build(files)

        b, t, ref = files["bundle"], files["tmp"], files["ref"]
        post = up.job_named(dag, "post-lua")
        assert str(post.shell) == (
            f"sentieon driver --reference {ref} --thread_count 2 "
            f"--algo Lua {b}/post_annot.model "
            f"--str-model {t}/sample-str_model "
            f"--hap-table {t}/haplen.tsv.gz "
            f"{t}/sample-dnascope_transfer.vcf.gz "
            f"{t}/sample-dnascope_nofilt.vcf.gz"
        )
        assert up.dep_names(dag, post) == ["haplen", "merge-trim-concat"]
        assert up.dep_names(dag, up.job_named(dag, "model-apply")) == [
            "post-lua"
        ]


class TestPangenomeValidation:
    @pytest.mark.parametrize("member", ["post.lua", "fit.lua"])
    def test_a_missing_member_is_refused(self, files, member):
        pipeline = up.pangenome_pipeline(files)
        write_flow_bundle(
            files["bundle"],
            ILLUMINA_CALLING,
            [m for m in ILLUMINA_MEMBERS if m != member],
        )
        up.exits_with(pipeline.validate_bundle, pipeline.logger, member)

    def test_an_unknown_key_is_refused(self, files):
        pipeline = up.pangenome_pipeline(files)
        write_flow_bundle(
            files["bundle"],
            {**ILLUMINA_CALLING, "preCalling": {}},
            ILLUMINA_MEMBERS,
        )
        up.exits_with(
            pipeline.validate_bundle,
            pipeline.logger,
            "a key this version does not support: 'preCalling'. A later "
            "version of sentieon-cli may be needed.",
        )

    def test_the_declared_versions_are_checked(self, files, monkeypatch):
        checked = []

        def check_version(cmd, version):
            checked.append((cmd, version))
            return False

        monkeypatch.setattr(util, "check_version", check_version)
        pipeline = up.pangenome_pipeline(files, skip_version_check=False)
        write_flow_bundle(
            files["bundle"],
            {**ILLUMINA_CALLING, "minVersions": {"sentieon driver": "202606"}},
            ILLUMINA_MEMBERS,
        )
        with pytest.raises(SystemExit):
            pipeline.validate_bundle()
        assert checked[-1] == (
            "sentieon driver",
            packaging.version.Version("202606"),
        )

    def test_no_ultima_pe_warning_for_other_platforms(self, files):
        pipeline = pangenome(
            files, ILLUMINA_CALLING, ILLUMINA_MEMBERS, bed=None
        )
        assert not any(
            "UltimaPE" in line for line in up.logged(pipeline.logger.warning)
        )


# --- The linear pipeline --------------------------------------------------


class TestLinearFlow:
    CALLING = STR_GOP_CALLING
    MEMBERS = ["dnascope.model", "post_annot.model"]

    def test_algo_and_post(self, files):
        dag = up.build(linear(files, self.CALLING, self.MEMBERS))

        b, t = files["bundle"], files["tmp"]
        call = str(up.job_named(dag, "dnascope").shell)
        assert call.startswith("sentieon driver ")
        assert call.endswith(
            f"--pcr_indel_model NONE {str(files['out'])[:-7]}_tmp.vcf.gz "
            + CALIBRATE.format(b=b, t=t)
        )
        post = up.job_named(dag, "post-lua")
        assert str(post.shell) == (
            f"sentieon driver --reference {files['ref']} --thread_count 2 "
            f"--interval {files['bed']} --algo Lua {b}/post_annot.model "
            f"--str-model {t}/sample-str_model "
            f"{t}/sample-dnascope_transfer.vcf.gz "
            f"{t}/sample-dnascope_nofilt.vcf.gz"
        )
        assert up.dep_names(dag, post) == ["merge-trim-concat"]
        assert up.dep_names(dag, up.job_named(dag, "model-apply")) == [
            "post-lua"
        ]

    def test_a_hap_table_is_refused(self, files):
        calling = {
            "hapTable": {"script": "post.lua"},
            "post": {"script": "post.lua", "args": ["{hap_table}"]},
        }
        pipeline = linear(files, calling, ["dnascope.model", "post.lua"])
        up.exits_with(
            pipeline.validate, pipeline.logger, "needs a hap table"
        )

    def test_a_missing_member_is_refused(self, files):
        pipeline = linear(files, self.CALLING, ["dnascope.model"])
        up.exits_with(pipeline.validate, pipeline.logger, "post_annot.model")

    def test_an_unknown_key_is_refused(self, files):
        pipeline = linear(files, {"steps": []}, self.MEMBERS)
        up.exits_with(pipeline.validate, pipeline.logger, "'steps'")

    def test_skip_small_variants_checks_nothing(self, files):
        pipeline = linear(
            files, self.CALLING, [], skip_small_variants=True, gvcf=True
        )
        pipeline.validate()
        pipeline.logger.error.assert_not_called()

    def test_a_bundle_without_steps_is_unchanged(self, files):
        dag = up.build(linear(files, None, ["dnascope.model"]))

        assert "post-lua" not in [job.name for job in up.all_jobs(dag)]
        assert "--algo Lua" not in str(up.job_named(dag, "dnascope").shell)
