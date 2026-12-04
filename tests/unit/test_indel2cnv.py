"""
Unit tests for the `indel2cnv.py` helper script.

The script is not importable as part of the package (the `scripts`
directory has no `__init__.py`), so its helpers are loaded from the file
path, and the end-to-end tests run it the way the pipeline does, with
`sys.executable`.
"""

import gzip
import importlib.util
import pathlib
import random
import subprocess
import sys

import pytest
import vcflib

SCRIPT = (
    pathlib.Path(__file__).resolve().parents[2]
    / "sentieon_cli"
    / "scripts"
    / "indel2cnv.py"
)


def _load_script():
    spec = importlib.util.spec_from_file_location("indel2cnv", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


indel2cnv = _load_script()

LINE_WIDTH = 60
FLANK_LEN = 3000
UNIT_LEN = 600
N_COPIES = 3


def _random_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_fasta(path, name, seq):
    """Write a single-contig FASTA and its .fai"""
    lines = [seq[i : i + LINE_WIDTH] for i in range(0, len(seq), LINE_WIDTH)]
    header = f">{name}\n"
    path.write_text(header + "\n".join(lines) + "\n")
    fai = (
        f"{name}\t{len(seq)}\t{len(header)}\t{LINE_WIDTH}\t{LINE_WIDTH + 1}\n"
    )
    pathlib.Path(str(path) + ".fai").write_text(fai)


@pytest.fixture(scope="module")
def tandem_array():
    """A reference with a three-copy tandem array and an INS of one more copy

    Returns the reference sequence, the repeat unit and the 0-based position
    of the INS anchor base (the last base of the array).
    """
    rng = random.Random(7)
    unit = _random_seq(rng, UNIT_LEN)
    left = _random_seq(rng, FLANK_LEN)
    right = _random_seq(rng, FLANK_LEN)
    seq = left + unit * N_COPIES + right
    anchor = len(left) + UNIT_LEN * N_COPIES - 1
    return seq, unit, anchor


def _write_vcf(path, seq, unit, anchor):
    """Write a bgzipped, indexed VCF with the INS of one more unit"""
    header = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chr1,length={len(seq)}>",
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    # The VCF alleles are uppercase whatever the case of the reference
    ref_base = seq[anchor].upper()
    record = (
        f"chr1\t{anchor + 1}\t.\t{ref_base}\t{ref_base + unit.upper()}\t60\t"
        f"PASS\tSVTYPE=INS;SVLEN={UNIT_LEN}\tGT\t0/1"
    )
    out = vcflib.VCF(str(path), "w")
    out.headers = header
    out.parse_header()
    out.emit_header()
    out.emit(out.parse(record))
    out.close()


def _run(tmp_path, tag, seq, unit, anchor):
    fasta = tmp_path / f"{tag}.fa"
    _write_fasta(fasta, "chr1", seq)
    in_vcf = tmp_path / f"{tag}.in.vcf.gz"
    _write_vcf(in_vcf, seq, unit, anchor)
    out_vcf = tmp_path / f"{tag}.out.vcf.gz"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            str(fasta),
            str(in_vcf),
            str(out_vcf),
            "-t",
            "1",
        ],
        check=True,
        capture_output=True,
    )
    with gzip.open(out_vcf, "rt") as fp:
        return [line for line in fp if not line.startswith("#")]


def test_reference_get_uppercases_soft_masked_bases(tmp_path):
    fasta = tmp_path / "ref.fa"
    _write_fasta(fasta, "chr1", "ACGTacgtNNnn" * 20)
    ref = indel2cnv.Reference(str(fasta))
    assert ref.get("chr1", 0, 12) == "ACGTACGTNNNN"
    # A range that crosses a line break
    assert ref.get("chr1", 58, 62) == "NNAC"


def test_soft_masked_reference_matches_uppercase(tmp_path, tandem_array):
    """A soft-masked repeat must give the same DUP as an uppercase one"""
    seq, unit, anchor = tandem_array
    upper = _run(tmp_path, "upper", seq, unit, anchor)
    assert any("<DUP>" in line for line in upper)

    array_start = anchor + 1 - UNIT_LEN * N_COPIES
    masked_seq = (
        seq[:array_start]
        + seq[array_start : anchor + 1].lower()
        + seq[anchor + 1 :]
    )
    masked = _run(tmp_path, "masked", masked_seq, unit, anchor)
    assert masked == upper
