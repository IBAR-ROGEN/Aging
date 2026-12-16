"""Bismark .cov column positions used by the genome-wide reader."""

from __future__ import annotations

import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPT = _REPO_ROOT / "scripts" / "clock" / "ont_vs_bisulfite_genomewide.py"
_HELPER = _REPO_ROOT / "scripts" / "clock" / "ont_clock_site_coverage.py"


def _load(name: str, path: Path) -> object:
    cached = sys.modules.get(name)
    if cached is not None:
        return cached
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_bismark_cov_uses_chromosome_and_methylated_counts(tmp_path: Path) -> None:
    """Six-column Bismark coverage: chrom, start, end, percent, n_meth, n_unmeth."""
    genomewide = _load("ont_vs_bisulfite_genomewide", _SCRIPT)
    helpers = _load("ont_clock_site_coverage", _HELPER)
    path = tmp_path / "CpG.gz.bismark.cov.gz"
    rows = [
        "chr1\t10\t10\t50.0\t1\t1",
        "chr1\t11\t11\t100\t2\t0",
        "chr20\t5\t5\t0\t0\t4",
    ]
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(rows) + "\n")
    merged = genomewide.load_bismark_cov(path, helpers).sort(["chrom", "start"])
    assert merged.height == 2
    paired = merged.row(0, named=True)
    assert paired["chrom"] == "chr1"
    assert paired["start"] == 9
    assert paired["n_meth"] == 3
    assert paired["n_unmeth"] == 1
    assert paired["fraction"] == pytest.approx(0.75)
    singleton = merged.row(1, named=True)
    assert singleton["chrom"] == "chr20"
    assert singleton["start"] == 4
    assert singleton["n_unmeth"] == 4


def test_bismark_cov_refuses_bare_integer_contigs(tmp_path: Path) -> None:
    genomewide = _load("ont_vs_bisulfite_genomewide", _SCRIPT)
    helpers = _load("ont_clock_site_coverage", _HELPER)
    path = tmp_path / "bare.cov.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("1\t10\t10\t50\t1\t1\n")
    with pytest.raises(AssertionError, match="bare integers"):
        genomewide.load_bismark_cov(path, helpers)
