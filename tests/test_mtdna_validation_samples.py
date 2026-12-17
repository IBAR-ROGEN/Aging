"""Synthetic fixtures for mtDNA validation-samples gate (no real accessions)."""

from __future__ import annotations

from pathlib import Path

import pytest

from rogen_aging.mtdna.validation_samples import (
    REQUIRED_COLUMNS,
    ValidationSamplesError,
    require_for_concordance,
    validate_mtdna_validation_samples,
)


def _write_csv(path: Path, rows: list[dict[str, str]], columns: list[str] | None = None) -> Path:
    cols = columns if columns is not None else list(REQUIRED_COLUMNS)
    lines = [",".join(cols)]
    for row in rows:
        lines.append(",".join(row[c] for c in cols))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _public_row(i: int) -> dict[str, str]:
    # Synthetic identifiers only — not real accessions or haplogroup claims.
    return {
        "sample_id": f"SYNTH_PUBLIC_{i:02d}",
        "expected_haplogroup": f"H{i}",
        "haplogroup_source": "synthetic_fixture",
        "alignment_accession": f"SYNTH_ACC_{i:02d}",
        "access": "public",
    }


def test_validate_accepts_ten_public_synthetic_rows(tmp_path: Path) -> None:
    path = _write_csv(tmp_path / "ok.csv", [_public_row(i) for i in range(1, 11)])
    frame = validate_mtdna_validation_samples(path)
    assert frame.height == 10


def test_validate_rejects_missing_columns(tmp_path: Path) -> None:
    cols = [c for c in REQUIRED_COLUMNS if c != "alignment_accession"]
    rows = [
        {k: v for k, v in _public_row(i).items() if k != "alignment_accession"}
        for i in range(1, 11)
    ]
    path = _write_csv(tmp_path / "missing_col.csv", rows, columns=cols)
    with pytest.raises(ValidationSamplesError, match="missing columns"):
        validate_mtdna_validation_samples(path)


def test_validate_rejects_empty_cells(tmp_path: Path) -> None:
    rows = [_public_row(i) for i in range(1, 11)]
    rows[0]["expected_haplogroup"] = ""
    path = _write_csv(tmp_path / "empty.csv", rows)
    with pytest.raises(ValidationSamplesError, match="empty cells"):
        validate_mtdna_validation_samples(path)


def test_validate_rejects_duplicate_sample_id(tmp_path: Path) -> None:
    rows = [_public_row(i) for i in range(1, 11)]
    rows[9]["sample_id"] = rows[0]["sample_id"]
    path = _write_csv(tmp_path / "dup.csv", rows)
    with pytest.raises(ValidationSamplesError, match="duplicate sample_id"):
        validate_mtdna_validation_samples(path)


def test_validate_rejects_access_other_than_public_or_controlled(tmp_path: Path) -> None:
    rows = [_public_row(i) for i in range(1, 11)]
    rows[0]["access"] = "restricted"
    path = _write_csv(tmp_path / "bad_access.csv", rows)
    with pytest.raises(ValidationSamplesError, match="access values other than"):
        validate_mtdna_validation_samples(path)


def test_validate_rejects_controlled_rows(tmp_path: Path) -> None:
    rows = [_public_row(i) for i in range(1, 11)]
    rows.append(
        {
            "sample_id": "SYNTH_CONTROLLED_01",
            "expected_haplogroup": "U5",
            "haplogroup_source": "synthetic_fixture",
            "alignment_accession": "SYNTH_ACC_CTRL",
            "access": "controlled",
        }
    )
    path = _write_csv(tmp_path / "controlled.csv", rows)
    with pytest.raises(ValidationSamplesError, match="controlled-access"):
        validate_mtdna_validation_samples(path)


def test_validate_rejects_fewer_than_ten_public_rows(tmp_path: Path) -> None:
    path = _write_csv(tmp_path / "nine.csv", [_public_row(i) for i in range(1, 10)])
    with pytest.raises(ValidationSamplesError, match="fewer than 10 public"):
        validate_mtdna_validation_samples(path)


def test_concordance_refuses_when_file_absent(tmp_path: Path) -> None:
    missing = tmp_path / "does_not_exist.csv"
    with pytest.raises(ValidationSamplesError, match="not found"):
        require_for_concordance(missing)


def test_concordance_refuses_when_fewer_than_ten_public(tmp_path: Path) -> None:
    path = _write_csv(tmp_path / "nine.csv", [_public_row(i) for i in range(1, 10)])
    with pytest.raises(ValidationSamplesError, match="fewer than 10 public"):
        require_for_concordance(path)


def _load_extract_mod():
    import importlib.util
    import sys

    script = Path("scripts/mtdna/extract_and_call_mtdna.py")
    spec = importlib.util.spec_from_file_location("extract_and_call_mtdna_u8", script)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_extract_load_samples_refuses_absent(tmp_path: Path) -> None:
    mod = _load_extract_mod()
    missing = tmp_path / "absent.csv"
    with pytest.raises(Exception) as excinfo:
        mod.load_samples(missing)
    # typer.Exit subclasses click.exceptions.Exit (not always SystemExit).
    assert getattr(excinfo.value, "exit_code", getattr(excinfo.value, "code", None)) == 1


def test_extract_maps_legacy_columns_then_validates(tmp_path: Path) -> None:
    """Older README headers map on extract side; validator still sees U8 names."""
    import polars as pl

    mod = _load_extract_mod()
    legacy_cols = [
        "sample_id",
        "path_or_url",
        "published_haplogroup",
        "source_citation",
        "access",
    ]
    rows = []
    for i in range(1, 11):
        rows.append(
            {
                "sample_id": f"SYNTH_PUBLIC_{i:02d}",
                "path_or_url": f"SYNTH_ACC_{i:02d}",
                "published_haplogroup": f"H{i}",
                "source_citation": "synthetic_fixture",
                "access": "public",
            }
        )
    path = _write_csv(tmp_path / "legacy.csv", rows, columns=legacy_cols)
    mapped = mod.map_legacy_sample_columns(pl.read_csv(path, infer_schema_length=0))
    assert "alignment_accession" in mapped.columns
    assert "expected_haplogroup" in mapped.columns
    assert "haplogroup_source" in mapped.columns
    assert "path_or_url" not in mapped.columns
    frame = mod.load_samples(path)
    assert frame.height == 10
    assert list(frame.columns) == list(REQUIRED_COLUMNS)


def test_cli_validate_mtdna_samples_ok(tmp_path: Path) -> None:
    from typer.testing import CliRunner

    from rogen_aging.cli.validate_mtdna_samples import app

    path = _write_csv(tmp_path / "ok.csv", [_public_row(i) for i in range(1, 11)])
    result = CliRunner().invoke(app, ["--samples", str(path)])
    assert result.exit_code == 0
    assert "OK:" in result.stdout
    assert "n_public=10" in result.stdout
