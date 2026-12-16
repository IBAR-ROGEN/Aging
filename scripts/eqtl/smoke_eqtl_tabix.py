#!/usr/bin/env python3
"""Smoke test: 3 panel variants × 2 GTEx ge datasets via EqtlTabixClient.

Prints the real sumstats header, returned rows, and per-row / per-allele status.
Does NOT run the full panel. Rate-limited (≥2s between network requests).

Example:
    uv run python scripts/eqtl/smoke_eqtl_tabix.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import polars as pl
import typer

from rogen_aging.config import find_repo_root
from rogen_aging.eqtl.client import (
    METADATA_R7_URL,
    RESOURCE_ASSEMBLY,
    DatasetRef,
    EqtlTabixClient,
    PanelVariant,
    download_metadata_r7,
)
from rogen_aging.eqtl.stats import summarize_significant_counts

REPO_ROOT = find_repo_root()
DEFAULT_PANEL = REPO_ROOT / "data" / "processed" / "variants_47_input_v2.csv"
DEFAULT_LOCKED = REPO_ROOT / "analysis" / "eqtl" / "eqtl_datasets_used.tsv"
DEFAULT_CACHE = REPO_ROOT / "data" / "cache" / "eqtl_catalogue"
DEFAULT_META_CACHE = REPO_ROOT / "data" / "cache" / "eqtl_catalogue" / "dataset_metadata_r7.tsv"


def _load_panel_variants(path: Path, n: int) -> list[PanelVariant]:
    frame = pl.read_csv(
        path,
        schema_overrides={
            "chrom": pl.Utf8,
            "pos": pl.Int64,
            "ref": pl.Utf8,
            "alt": pl.Utf8,
            "rsid": pl.Utf8,
            "gene_symbol": pl.Utf8,
        },
    )
    variants: list[PanelVariant] = []
    for row in frame.head(n).iter_rows(named=True):
        chrom = str(row["chrom"]).removeprefix("chr")
        variants.append(
            PanelVariant(
                rsid=str(row["rsid"]),
                chrom=chrom,
                pos=int(row["pos"]),
                ref=str(row["ref"]).upper(),
                alt=str(row["alt"]).upper(),
                gene_symbol=str(row.get("gene_symbol") or ""),
            )
        )
    return variants


def main(
    panel: Path = typer.Option(DEFAULT_PANEL, "--panel"),
    locked_datasets: Path = typer.Option(DEFAULT_LOCKED, "--locked-datasets"),
    cache_dir: Path = typer.Option(DEFAULT_CACHE, "--cache-dir"),
    metadata_out: Path = typer.Option(DEFAULT_META_CACHE, "--metadata-out"),
    n_variants: int = typer.Option(3, "--n-variants"),
    n_datasets: int = typer.Option(2, "--n-datasets"),
    panel_assembly: str = typer.Option("GRCh38", "--panel-assembly"),
) -> None:
    """Resolve GTEx ge, compare to locked 14, smoke-query 3×2, then stop."""
    typer.echo("=== EqtlTabixClient smoke (no full panel) ===")
    typer.echo(f"resource_assembly={RESOURCE_ASSEMBLY} (Columns.md; metadata has no assembly col)")
    typer.echo(f"metadata_url={METADATA_R7_URL}")

    client = EqtlTabixClient(cache_dir=cache_dir, max_retries=4)
    client.check_assembly(panel_assembly)

    if not metadata_out.is_file():
        typer.echo(f"Downloading metadata to {metadata_out}")
        download_metadata_r7(metadata_out, client=client)
    else:
        typer.echo(f"Using cached metadata {metadata_out}")

    meta = client.load_metadata_table(metadata_out)
    gtex_ge = client.resolve_gtex_ge_datasets(meta)
    typer.echo(f"\n=== GTEx quant_method=ge datasets from metadata (n={len(gtex_ge)}) ===")
    for d in gtex_ge:
        typer.echo(f"  {d.dataset_id}\t{d.study_id}\t{d.tissue_label}\tn={d.sample_size}")

    locked = (
        pl.read_csv(locked_datasets, separator="\t", infer_schema_length=0)
        .get_column("dataset_id")
        .to_list()
    )
    locked_set = set(str(x) for x in locked)
    ge_ids = {d.dataset_id for d in gtex_ge}
    brain_blood = client.brain_and_blood_subset(gtex_ge)
    bb_ids = {d.dataset_id for d in brain_blood}

    typer.echo("\n=== Diff vs earlier-run 14 (13 brain + whole blood) ===")
    typer.echo(f"locked_n={len(locked_set)} gtex_ge_n={len(ge_ids)} brain_blood_ge_n={len(bb_ids)}")
    typer.echo(f"in locked but not GTEx-ge: {sorted(locked_set - ge_ids)}")
    typer.echo(
        f"in GTEx-ge but not locked (n={len(ge_ids - locked_set)}): {sorted(ge_ids - locked_set)}"
    )
    typer.echo(f"brain+blood ge vs locked symmetric diff: {sorted(bb_ids ^ locked_set)}")
    if bb_ids != locked_set:
        typer.echo("NOTE: brain+blood GTEx-ge set differs from locked 14 — not mapping silently.")
    else:
        typer.echo("brain+blood GTEx-ge set == locked 14 dataset_ids (exact).")

    # Smoke uses first n_datasets from brain+blood (resolved, not hard-coded IDs).
    smoke_datasets: list[DatasetRef] = brain_blood[:n_datasets]
    if len(smoke_datasets) < n_datasets:
        raise typer.Exit(code=1)
    typer.echo("\n=== Smoke datasets ===")
    for d in smoke_datasets:
        typer.echo(f"  {d.dataset_id}\t{d.tissue_label}\t{client.file_url(d)}")

    variants = _load_panel_variants(panel, n_variants)
    typer.echo("\n=== Smoke variants ===")
    for v in variants:
        typer.echo(f"  {v.rsid}\t{v.chrom}:{v.pos}\t{v.ref}/{v.alt}\thost={v.gene_symbol}")

    # Real header before any association parse.
    header = client.fetch_header(smoke_datasets[0])
    typer.echo("\n=== REAL SUMSTATS HEADER ===")
    typer.echo(header)
    for d in smoke_datasets[1:]:
        client.fetch_header(d)

    pair_results = []
    association_rows: list[dict[str, Any]] = []
    status_rows: list[dict[str, Any]] = []

    for dataset in smoke_datasets:
        for variant in variants:
            result = client.query_pair(
                variant=variant,
                dataset=dataset,
                header=client._headers_by_dataset.get(dataset.dataset_id, header),
            )
            pair_results.append(result)
            typer.echo(
                f"\n--- pair {dataset.dataset_id} × {variant.rsid} "
                f"status={result.status} cache_hit={result.cache_hit} attempts={result.attempts} ---"
            )
            if result.error:
                typer.echo(f"error: {result.error}")
            typer.echo("raw_body_lines:")
            if result.body.strip():
                for line in result.body.splitlines():
                    typer.echo(line)
            else:
                typer.echo("(empty)")

            parsed: list[dict[str, Any]] = []
            if result.status == "returned":
                parsed = client.apply_bh_within_query(
                    client.parse_tabix_rows(
                        header=result.header or header,
                        body=result.body,
                        variant=variant,
                        dataset=dataset,
                    )
                )
            # Per-allele status for this pair (BH already within this pair's rows).
            for allele in sorted({variant.ref, variant.alt}):
                allele_rows = [
                    r for r in parsed if str(r.get("eqtl_alt_allele", "")).upper() == allele
                ]
                st = client.variant_allele_status(
                    pair_results=[result],
                    association_rows=allele_rows,
                    allele=allele,
                )
                status_rows.append(
                    {
                        "rsid": variant.rsid,
                        "allele": allele,
                        "dataset_id": dataset.dataset_id,
                        "pair_status": result.status,
                        "variant_allele_status": st,
                        "n_parsed_rows": len(allele_rows),
                    }
                )
                typer.echo(f"status allele={allele}: {st} (parsed_rows={len(allele_rows)})")
            association_rows.extend(parsed)

    # Recompute BH across the full smoke return set (within-query for this smoke).
    association_rows = client.apply_bh_within_query(
        [
            {k: v for k, v in row.items() if k != "fdr_bh"} | {"fdr_bh": ""}
            for row in association_rows
        ]
    )
    typer.echo("\n=== Association rows after within-query BH ===")
    if not association_rows:
        typer.echo("(none)")
    for row in association_rows:
        typer.echo(
            json.dumps(
                {
                    k: row[k]
                    for k in row
                    if k
                    in {
                        "canonical_rsid",
                        "eqtl_alt_allele",
                        "tissue",
                        "dataset_id",
                        "gene_id",
                        "is_cis_to_annotated_gene",
                        "beta",
                        "pvalue",
                        "fdr_bh",
                        "fdr_correction",
                    }
                },
                sort_keys=True,
            )
        )

    host_map = {v.rsid: v.gene_symbol for v in variants}
    counts = summarize_significant_counts(association_rows, host_gene_by_rsid=host_map)
    typer.echo("\n=== Counts (smoke subset only; not full panel) ===")
    typer.echo(json.dumps(counts, indent=2))
    typer.echo("\n=== Status table ===")
    typer.echo(json.dumps(status_rows, indent=2))
    typer.echo("\nSTOP: smoke complete. Do not run full panel in this step.")


if __name__ == "__main__":
    typer.run(main)
