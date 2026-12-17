"""``validate_mtdna_samples`` console entry."""

from __future__ import annotations

from pathlib import Path

import typer

from rogen_aging.config import find_repo_root
from rogen_aging.mtdna.validation_samples import (
    DEFAULT_SAMPLES_PATH,
    ValidationSamplesError,
    validate_mtdna_validation_samples,
)

app = typer.Typer(
    add_completion=False,
    no_args_is_help=False,
    help="Validate data/external/mtdna_validation_samples.csv for concordance.",
)


@app.command()
def main(
    samples: Path | None = typer.Option(
        None,
        "--samples",
        help="CSV path (default: data/external/mtdna_validation_samples.csv).",
    ),
) -> None:
    """Validate schema, uniqueness, access, and ≥10 public rows."""
    path = samples if samples is not None else find_repo_root() / DEFAULT_SAMPLES_PATH
    try:
        frame = validate_mtdna_validation_samples(path)
    except FileNotFoundError as exc:
        typer.echo(f"FAIL: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except ValidationSamplesError as exc:
        typer.echo(f"FAIL: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"OK: {path} n_public={frame.height}")


def entry() -> None:
    app()


if __name__ == "__main__":
    entry()
