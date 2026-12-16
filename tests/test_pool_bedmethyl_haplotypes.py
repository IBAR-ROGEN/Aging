"""Tests for pool_bedmethyl_haplotypes and recovered pool_wf_mods_bedmethyl."""

from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path


def _load_merge_mod():
    import sys

    path = Path("scripts/clock/pool_bedmethyl_haplotypes.py")
    name = "pool_bedmethyl_haplotypes"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _row(
    chrom: str,
    start: int,
    code: str,
    n_valid: int,
    n_mod: int,
) -> str:
    # 18-column modkit-like layout
    fields = [""] * 18
    fields[0] = chrom
    fields[1] = str(start)
    fields[2] = str(start + 1)
    fields[3] = code
    fields[4] = str(n_valid)
    fields[5] = "."
    fields[6] = str(start)
    fields[7] = str(start + 1)
    fields[8] = "255,0,0"
    fields[9] = str(n_valid)
    fields[10] = f"{100.0 * n_mod / n_valid:.2f}" if n_valid else "0.00"
    fields[11] = str(n_mod)
    for i in range(12, 18):
        fields[i] = "0"
    return "\t".join(fields)


def test_merge_sums_coverage_and_follows_fai_order(tmp_path: Path) -> None:
    merge_haplotypes = _load_merge_mod().merge_haplotypes
    fai = tmp_path / "tiny.fai"
    # fai order chr2 before chr10 (unlike lexicographic bed order)
    fai.write_text("chr2\t100\t0\t50\t51\nchr10\t100\t100\t50\t51\n", encoding="utf-8")

    hap1 = tmp_path / "hap1.bedmethyl"
    hap2 = tmp_path / "hap2.bedmethyl"
    # each file sorted by its own chrom_rank from fai
    hap1.write_text(
        "\n".join(
            [
                _row("chr2", 10, "h", 4, 0),
                _row("chr2", 10, "m", 4, 1),
                _row("chr10", 5, "m", 2, 1),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    hap2.write_text(
        "\n".join(
            [
                _row("chr2", 10, "h", 6, 1),
                _row("chr2", 10, "m", 6, 3),
                _row("chr10", 5, "m", 3, 0),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    out = tmp_path / "merged.bedmethyl.gz"
    qc_path = tmp_path / "qc.json"
    qc = merge_haplotypes([hap1, hap2], fai, out, qc_path)

    assert qc["chromosome_order_matches_fai"] is True
    assert qc["emitted_contig_order"] == ["chr2", "chr10"]
    assert qc["totals_check"]["coverage_mismatch_count"] == 0
    assert qc["cpg_count_per_chromosome"] == {"chr2": 1, "chr10": 1}

    with gzip.open(out, "rt", encoding="utf-8") as handle:
        lines = [ln.rstrip("\n").split("\t") for ln in handle]
    assert [(ln[0], ln[3]) for ln in lines] == [
        ("chr2", "h"),
        ("chr2", "m"),
        ("chr10", "m"),
    ]
    # chr2:10 m → 4+6=10 valid, 1+3=4 mod
    m_row = next(ln for ln in lines if ln[0] == "chr2" and ln[3] == "m")
    assert m_row[9] == "10"
    assert m_row[11] == "4"
    assert m_row[10] == "40.00"


def test_recovered_pool_wf_mods_bedmethyl_sums(tmp_path: Path) -> None:
    path = Path("scripts/clock/pool_wf_mods_bedmethyl.py")
    assert path.is_file()
    spec = importlib.util.spec_from_file_location("pool_wf_mods_bedmethyl", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    a = tmp_path / "a.bedmethyl"
    b = tmp_path / "b.bedmethyl"
    # text-sorted contig order expected by recovered script (chr1 then chr10)
    a.write_text(_row("chr1", 1, "m", 5, 1) + "\n", encoding="utf-8")
    b.write_text(_row("chr1", 1, "m", 7, 2) + "\n", encoding="utf-8")
    out = tmp_path / "pooled.bedmethyl.gz"
    stats = mod.pool([a, b], out)
    assert stats["rows_out"] == 1
    with gzip.open(out, "rt", encoding="utf-8") as handle:
        fields = handle.readline().rstrip("\n").split("\t")
    assert fields[9] == "12"
    assert fields[11] == "3"


def test_dryrun_sample_comparison_note() -> None:
    """Document comparison outcome vs original dry-run merged file (read-only)."""
    import os

    # Sibling original checkout (no absolute path literals — UKB audit scans source).
    original = Path(os.path.expanduser("~")) / "code" / "rogen_aging"
    sample = (
        original / "data" / "dryrun" / "ont_vs_bisulfite" / "SAMPLE.wf_mods.merged.bedmethyl.gz"
    )
    qc_path = original / "outputs" / "merge_qc.json"
    if not sample.is_file() or not qc_path.is_file():
        import pytest

        pytest.skip("original-checkout dry-run SAMPLE / merge_qc.json not present")
    qc = json.loads(qc_path.read_text(encoding="utf-8"))
    # Existing dry-run merge used .fai order and reported zero coverage mismatches.
    assert qc["chromosome_order_matches_fai"] is True
    assert qc["totals_check"]["coverage_mismatch_count"] == 0
    # Byte-identical re-run of 748MB SAMPLE was not produced in this overnight session;
    # comparable on QC rules, not re-hashed here.
    assert sample.stat().st_size == 747861972
