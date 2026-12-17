"""Validate ``data/external/mtdna_validation_samples.csv`` for concordance gates.

Schema (U8 overnight contract):
``sample_id``, ``expected_haplogroup``, ``haplogroup_source``,
``alignment_accession``, ``access``.

Rules:
- required columns present
- no empty cells in required columns
- unique ``sample_id``
- ``access`` is only ``public`` or ``controlled``
- reject every row with ``access=controlled``
- require at least 10 ``public`` rows
"""

from __future__ import annotations

from pathlib import Path
from typing import Final

import polars as pl

REQUIRED_COLUMNS: Final[tuple[str, ...]] = (
    "sample_id",
    "expected_haplogroup",
    "haplogroup_source",
    "alignment_accession",
    "access",
)

ALLOWED_ACCESS: Final[frozenset[str]] = frozenset({"public", "controlled"})
MIN_PUBLIC_ROWS: Final[int] = 10

DEFAULT_SAMPLES_PATH: Final[Path] = Path("data") / "external" / "mtdna_validation_samples.csv"


class ValidationSamplesError(ValueError):
    """Samples CSV failed the concordance validation gate."""


def validate_mtdna_validation_frame(frame: pl.DataFrame) -> pl.DataFrame:
    """Validate an in-memory samples table; return public rows only.

    Expects U8 column names. Does not rename legacy headers (that is extract-side).
    """
    missing = [col for col in REQUIRED_COLUMNS if col not in frame.columns]
    if missing:
        raise ValidationSamplesError(f"missing columns: {missing}")

    selected = frame.select(list(REQUIRED_COLUMNS))
    for col in REQUIRED_COLUMNS:
        stripped = selected[col].cast(pl.Utf8).fill_null("").str.strip_chars()
        empty_n = int((stripped == "").sum())
        if empty_n > 0:
            raise ValidationSamplesError(f"empty cells in column {col!r} (n={empty_n})")

    cleaned = selected.with_columns(
        [pl.col(c).cast(pl.Utf8).str.strip_chars().alias(c) for c in REQUIRED_COLUMNS]
    )

    ids = cleaned["sample_id"].to_list()
    if len(ids) != len(set(ids)):
        raise ValidationSamplesError("duplicate sample_id values")

    access_values = set(cleaned["access"].to_list())
    bad_access = sorted(access_values - ALLOWED_ACCESS)
    if bad_access:
        raise ValidationSamplesError(f"access values other than public/controlled: {bad_access}")

    controlled = cleaned.filter(pl.col("access") == "controlled")
    if controlled.height > 0:
        raise ValidationSamplesError(
            f"controlled-access rows are not allowed (n={controlled.height})"
        )

    public = cleaned.filter(pl.col("access") == "public")
    if public.height < MIN_PUBLIC_ROWS:
        raise ValidationSamplesError(
            f"fewer than {MIN_PUBLIC_ROWS} public rows (n_public={public.height})"
        )

    return public


def validate_mtdna_validation_samples(path: Path) -> pl.DataFrame:
    """Load and validate the samples CSV; return public rows only.

    Raises:
        ValidationSamplesError: on any schema or content rule failure.
        FileNotFoundError: when ``path`` is missing.
    """
    if not path.is_file():
        raise FileNotFoundError(f"mtdna validation samples CSV not found: {path}")

    return validate_mtdna_validation_frame(pl.read_csv(path, infer_schema_length=0))


def require_for_concordance(path: Path) -> pl.DataFrame:
    """Concordance preflight: refuse when the samples file is absent or invalid.

    Wraps :func:`validate_mtdna_validation_samples` so callers can treat absence
    and content failures as a single refusal path.
    """
    try:
        return validate_mtdna_validation_samples(path)
    except FileNotFoundError as exc:
        raise ValidationSamplesError(str(exc)) from exc
