"""
Calling steps declared by a model bundle

A model bundle can ask for extra steps around the DNAscope pass through the
``calling`` object of its ``bundle_info.json``::

    "calling": {
      "minVersions": {"sentieon driver": "202503.05"},
      "members": ["read_tables.tsv"],
      "readFilters": ["UltimaReadFilter,remove_t0_tp=0,keep_oq=true"],
      "env": {"HMGL_TABLES": "{bundle}"},
      "algos": [
        {"name": "repeat_model", "algo": "RepeatModel",
         "args": ["--min_map_qual", "1"]}
      ],
      "hapTable": {"script": "post.model"},
      "post": {
        "script": "post.model",
        "args": ["--repeat-model", "{repeat_model}",
                 "--hap-table", "{hap_table}"]
      }
    }

Every key is optional:

* ``readFilters`` and ``env`` are added to the calling pass.
* ``algos`` are extra algos of the calling pass, after DNAscope. Each one
  writes a file in the run's temporary directory, passed as the algo's
  last argument or in place of ``{output}``.
* ``hapTable`` builds the table of homopolymer run lengths on the sample's
  haplotypes with the ``hapslice`` and ``haplen`` entries of ``script``. It
  needs a pipeline that samples haplotypes from a pangenome.
* ``post`` runs ``script`` with ``--algo Lua`` on the VCF that DNAModelApply
  would read, and DNAModelApply reads its output.
* ``members`` are bundle files the steps need that are not named elsewhere,
  and ``minVersions`` are the oldest tool versions that can run them.

Scripts are bundle members, encoded as model files: the driver does not
read a plain Lua script from a bundle. Strings in ``env`` and ``args`` may hold
placeholders: ``{bundle}`` is the bundle's path, ``{hap_table}`` the hap
table, and ``{<name>}`` the file of the algo with that name. A step waits
for the files it names, so a calling pass that names ``{hap_table}`` runs
after the table is built. The calling pass cannot name the file of one of
its own algos.

An unknown key is an error: a bundle that needs a step this version cannot
run must not be used without it.
"""

from dataclasses import dataclass, field
import logging
import pathlib
import re
import sys
from typing import Any, Dict, Iterable, List, Mapping, Optional, Set, Tuple

import packaging.version

from ..driver import BaseAlgo, RawAlgo

# The key of bundle_info.json
CALLING_KEY = "calling"

BUNDLE = "bundle"
HAP_TABLE = "hap_table"
OUTPUT = "output"
RESERVED_NAMES = (BUNDLE, HAP_TABLE, OUTPUT)

PLACEHOLDER = re.compile(r"\{([A-Za-z_][A-Za-z0-9_]*)\}")
NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
BUNDLE_MEMBER = re.compile(r"\{bundle\}/([^/\s{}]+)")

HAP_TABLE_FILE = "haplen.tsv.gz"


class CallingFlowError(ValueError):
    """The bundle's calling steps cannot be used"""


def placeholders(strings: Iterable[str]) -> Set[str]:
    """The placeholder names in ``strings``"""
    names: Set[str] = set()
    for text in strings:
        names.update(PLACEHOLDER.findall(text))
    return names


@dataclass(frozen=True)
class PassAlgo:
    """An extra algo of the calling pass"""

    name: str
    algo: str
    args: Tuple[str, ...] = ()
    # The output's file name; `sample-<name>` when unset
    file: Optional[str] = None

    @property
    def file_name(self) -> str:
        return self.file or f"sample-{self.name}"


@dataclass(frozen=True)
class HapTableStep:
    """The hap-length table, built with two entries of a bundle script"""

    script: str
    slice_entry: str = "hapslice"
    table_entry: str = "haplen"


@dataclass(frozen=True)
class PostStep:
    """A Lua pass over the VCF, before DNAModelApply"""

    script: str
    args: Tuple[str, ...] = ()
    entry: Optional[str] = None


@dataclass(frozen=True)
class CallingFlow:
    """The calling steps a bundle asks for"""

    read_filters: Tuple[str, ...] = ()
    env: Mapping[str, str] = field(default_factory=dict)
    algos: Tuple[PassAlgo, ...] = ()
    hap_table: Optional[HapTableStep] = None
    post: Optional[PostStep] = None
    members: Tuple[str, ...] = ()
    min_versions: Mapping[str, packaging.version.Version] = field(
        default_factory=dict
    )

    def __post_init__(self) -> None:
        names = [algo.name for algo in self.algos]
        for name in names:
            if not NAME.match(name):
                raise CallingFlowError(f"'{name}' is not a valid algo name")
            if name in RESERVED_NAMES:
                raise CallingFlowError(
                    f"'{name}' is reserved and cannot name an algo"
                )
            if names.count(name) > 1:
                raise CallingFlowError(f"more than one algo is named '{name}'")

        # The calling pass reads files made before it; the post step may
        # also read the files the calling pass writes
        before_pass = {BUNDLE}
        if self.hap_table is not None:
            before_pass.add(HAP_TABLE)
        self.check_names("env", self.env.values(), before_pass)
        for algo in self.algos:
            self.check_names(
                f"algo '{algo.name}'", algo.args, before_pass | {OUTPUT}
            )
        if self.post is not None:
            self.check_names(
                "post", self.post.args, before_pass | set(names)
            )

        if self.hap_table is not None and HAP_TABLE not in self.pass_names():
            if HAP_TABLE not in self.post_names():
                raise CallingFlowError(
                    "hapTable is set, but no step uses {hap_table}"
                )

    @staticmethod
    def check_names(
        where: str, strings: Iterable[str], known: Set[str]
    ) -> None:
        unknown = sorted(placeholders(strings) - known)
        if not unknown:
            return
        name = unknown[0]
        if name == HAP_TABLE:
            reason = "hapTable is not set"
        elif name == OUTPUT:
            reason = "only an algo has an output"
        else:
            reason = "it is not a file this step can read"
        raise CallingFlowError(f"{where} uses {{{name}}}, but {reason}")

    def pass_names(self) -> Set[str]:
        """The placeholders of the calling pass"""
        strings: List[str] = list(self.env.values())
        for algo in self.algos:
            strings.extend(algo.args)
        return placeholders(strings)

    def post_names(self) -> Set[str]:
        """The placeholders of the post step"""
        return placeholders(self.post.args) if self.post else set()

    def required_members(self) -> List[str]:
        """The bundle members the steps read, without repeats"""
        members: List[str] = list(self.members)
        if self.hap_table is not None:
            members.append(self.hap_table.script)
        if self.post is not None:
            members.append(self.post.script)
        strings: List[str] = list(self.env.values())
        for algo in self.algos:
            strings.extend(algo.args)
        if self.post is not None:
            strings.extend(self.post.args)
        for text in strings:
            members.extend(BUNDLE_MEMBER.findall(text))
        return list(dict.fromkeys(members))

    def missing_members(self, bundle_members: Iterable[str]) -> List[str]:
        """The required members that ``bundle_members`` lacks"""
        present = set(bundle_members)
        return [m for m in self.required_members() if m not in present]

    @classmethod
    def from_bundle_info(
        cls, bundle_info: Mapping[str, Any]
    ) -> Optional["CallingFlow"]:
        """The flow of a ``bundle_info.json``, or None when it has none"""
        if CALLING_KEY not in bundle_info:
            return None
        return cls.from_json(bundle_info[CALLING_KEY])

    @classmethod
    def from_json(cls, obj: Any) -> "CallingFlow":
        """Parse the ``calling`` object, refusing what is not understood"""
        top = _object(obj, CALLING_KEY)
        _only_keys(
            top,
            CALLING_KEY,
            (
                "minVersions",
                "members",
                "readFilters",
                "env",
                "algos",
                "hapTable",
                "post",
            ),
        )

        algos: List[PassAlgo] = []
        for i, item in enumerate(_list(top.get("algos", []), "algos")):
            where = f"algos[{i}]"
            entry = _object(item, where)
            _only_keys(entry, where, ("name", "algo", "args", "file"))
            file_name = entry.get("file")
            if file_name is not None:
                file_name = _file_name(file_name, f"{where}.file")
            algos.append(
                PassAlgo(
                    name=_string(entry.get("name"), f"{where}.name"),
                    algo=_string(entry.get("algo"), f"{where}.algo"),
                    args=_strings(entry.get("args", []), f"{where}.args"),
                    file=file_name,
                )
            )

        hap_table: Optional[HapTableStep] = None
        if "hapTable" in top:
            entry = _object(top["hapTable"], "hapTable")
            _only_keys(entry, "hapTable", ("script",))
            hap_table = HapTableStep(
                script=_file_name(entry.get("script"), "hapTable.script")
            )

        post: Optional[PostStep] = None
        if "post" in top:
            entry = _object(top["post"], "post")
            _only_keys(entry, "post", ("script", "args", "entry"))
            post_entry = entry.get("entry")
            if post_entry is not None:
                post_entry = _string(post_entry, "post.entry")
            post = PostStep(
                script=_file_name(entry.get("script"), "post.script"),
                args=_strings(entry.get("args", []), "post.args"),
                entry=post_entry,
            )

        env = _object(top.get("env", {}), "env")
        min_versions: Dict[str, packaging.version.Version] = {}
        for cmd, text in _object(
            top.get("minVersions", {}), "minVersions"
        ).items():
            try:
                min_versions[cmd] = packaging.version.Version(
                    _string(text, f"minVersions.{cmd}")
                )
            except packaging.version.InvalidVersion:
                raise CallingFlowError(
                    f"minVersions.{cmd} is not a version: '{text}'"
                ) from None

        return cls(
            read_filters=_strings(top.get("readFilters", []), "readFilters"),
            env={k: _string(v, f"env.{k}") for k, v in env.items()},
            algos=tuple(algos),
            hap_table=hap_table,
            post=post,
            members=tuple(
                _file_name(m, "members")
                for m in _list(top.get("members", []), "members")
            ),
            min_versions=min_versions,
        )


@dataclass(frozen=True)
class FlowFiles:
    """The files of a run's calling flow, by placeholder name"""

    paths: Mapping[str, pathlib.Path]

    @classmethod
    def for_run(
        cls, flow: CallingFlow, bundle: pathlib.Path, tmp_dir: pathlib.Path
    ) -> "FlowFiles":
        paths: Dict[str, pathlib.Path] = {BUNDLE: bundle}
        if flow.hap_table is not None:
            paths[HAP_TABLE] = tmp_dir.joinpath(HAP_TABLE_FILE)
        for algo in flow.algos:
            paths[algo.name] = tmp_dir.joinpath(algo.file_name)
        return cls(paths=paths)

    def __getitem__(self, name: str) -> pathlib.Path:
        return self.paths[name]

    def member(self, name: str) -> pathlib.Path:
        """The path of a bundle member"""
        return self.paths[BUNDLE].joinpath(name)

    def expand(self, text: str, **extra: pathlib.Path) -> str:
        """``text`` with its placeholders replaced by paths"""

        def path_of(match: "re.Match[str]") -> str:
            name = match.group(1)
            return str(extra[name] if name in extra else self.paths[name])

        return PLACEHOLDER.sub(path_of, text)

    def env(self, flow: CallingFlow) -> Dict[str, str]:
        """The environment of the calling pass"""
        return {k: self.expand(v) for k, v in flow.env.items()}

    def pass_algos(self, flow: CallingFlow) -> List[BaseAlgo]:
        """The extra algos of the calling pass"""
        algos: List[BaseAlgo] = []
        for algo in flow.algos:
            output = self.paths[algo.name]
            args = [self.expand(arg, output=output) for arg in algo.args]
            if OUTPUT not in placeholders(algo.args):
                args.append(str(output))
            algos.append(RawAlgo(algo.algo, args))
        return algos

    def post_args(self, flow: CallingFlow) -> Tuple[str, ...]:
        """The arguments of the post step, before its input and output"""
        if flow.post is None:
            return ()
        return tuple(self.expand(arg) for arg in flow.post.args)


def load_calling_flow(
    logger: logging.Logger, bundle_info: Mapping[str, Any]
) -> Optional[CallingFlow]:
    """The calling steps ``bundle_info`` declares, if any.

    Exits when they are declared but cannot be used.
    """
    try:
        return CallingFlow.from_bundle_info(bundle_info)
    except CallingFlowError as err:
        logger.error(
            "The calling steps of the model bundle cannot be used: %s. A "
            "later version of sentieon-cli may be needed.",
            err,
        )
        sys.exit(2)


def check_calling_flow(
    logger: logging.Logger,
    flow: CallingFlow,
    bundle_members: Iterable[str],
    *,
    haplotypes: bool,
) -> None:
    """Exit unless the bundle and the pipeline can run ``flow``.

    ``haplotypes`` says whether the pipeline samples the haplotypes the hap
    table is built from.
    """
    missing = flow.missing_members(bundle_members)
    if missing:
        logger.error(
            "Expected model files not found in the model bundle file: %s",
            ", ".join(missing),
        )
        sys.exit(2)
    if flow.hap_table is not None and not haplotypes:
        logger.error(
            "The model bundle needs a hap table, which this pipeline cannot "
            "build. Use the bundle with a pangenome pipeline."
        )
        sys.exit(2)


def _object(value: Any, where: str) -> Dict[str, Any]:
    if not isinstance(value, dict):
        raise CallingFlowError(f"{where} is not an object")
    return value


def _list(value: Any, where: str) -> List[Any]:
    if not isinstance(value, list):
        raise CallingFlowError(f"{where} is not a list")
    return value


def _string(value: Any, where: str) -> str:
    if not isinstance(value, str) or not value:
        raise CallingFlowError(f"{where} is not a string")
    return value


def _strings(value: Any, where: str) -> Tuple[str, ...]:
    return tuple(
        _string(item, f"{where}[{i}]")
        for i, item in enumerate(_list(value, where))
    )


def _file_name(value: Any, where: str) -> str:
    """A plain file name: a bundle member or a file of the temporary dir"""
    name = _string(value, where)
    if "/" in name or name in (".", "..") or PLACEHOLDER.search(name):
        raise CallingFlowError(f"{where} is not a file name: '{name}'")
    return name


def _only_keys(
    obj: Mapping[str, Any], where: str, known: Iterable[str]
) -> None:
    unknown = sorted(set(obj) - set(known))
    if unknown:
        raise CallingFlowError(
            f"{where} has a key this version does not support: "
            f"'{unknown[0]}'"
        )
