#!/usr/bin/env python3
"""December overnight eQTL Catalogue run via this branch's EqtlTabixClient.

Variants: only ``data/processed/variants_47_input_v2.csv`` (INPUT_MANIFEST).
Datasets: r7 metadata GTEx ``quant_method=ge`` ∩ brain+blood (must be exactly 14).
Non-biallelic / A-T or C-G strand-ambiguous alleles go to
``outputs/eqtl_needs_manual_resolution.csv`` (never silently pick first ALT).
Rate limit ≥2s; disk cache; resume from cache; failed requests keep error text.

Does not commit outputs/. No biology interpretation.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import polars as pl
import typer

from rogen_aging.config import find_repo_root
from rogen_aging.eqtl.client import (
    ASSOCIATION_COLUMNS,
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
DEFAULT_META = DEFAULT_CACHE / "dataset_metadata_r7.tsv"
DEFAULT_OUT_ASSOC = REPO_ROOT / "outputs" / "eqtl_associations_full.csv"
DEFAULT_OUT_MANIFEST = REPO_ROOT / "outputs" / "eqtl_run_manifest.json"
DEFAULT_OUT_MANUAL = REPO_ROOT / "outputs" / "eqtl_needs_manual_resolution.csv"
DEFAULT_SUMMARY = REPO_ROOT / "docs" / "eqtl_run_summary.md"
EXPECTED_PANEL_N = 47
EXPECTED_DATASET_N = 14
STRAND_AMBIGUOUS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def _load_panel(path: Path) -> pl.DataFrame:
    if not path.is_file():
        raise typer.BadParameter(f"STOP: panel missing: {path}")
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
    if frame.height != EXPECTED_PANEL_N:
        raise typer.BadParameter(
            f"STOP: panel row count {frame.height} != {EXPECTED_PANEL_N} from INPUT_MANIFEST"
        )
    return frame


def _manual_reason(ref: str, alt: str) -> str | None:
    ref_u = ref.strip().upper()
    alt_u = alt.strip().upper()
    if "," in alt_u or "/" in alt_u or ";" in alt_u:
        return "non_biallelic_multi_allelic_alt"
    if len(ref_u) != 1 or len(alt_u) != 1 or any(c not in "ACGT" for c in ref_u + alt_u):
        return "non_biallelic_or_non_snv"
    if (ref_u, alt_u) in STRAND_AMBIGUOUS:
        return "strand_ambiguous_AT_or_CG"
    return None


def _to_panel_variant(row: dict[str, Any]) -> PanelVariant:
    chrom = str(row["chrom"]).removeprefix("chr")
    return PanelVariant(
        rsid=str(row["rsid"]),
        chrom=chrom,
        pos=int(row["pos"]),
        ref=str(row["ref"]).upper(),
        alt=str(row["alt"]).upper(),
        gene_symbol=str(row.get("gene_symbol") or ""),
    )


def main(
    panel: Path = typer.Option(DEFAULT_PANEL, "--panel"),
    locked_datasets: Path = typer.Option(DEFAULT_LOCKED, "--locked-datasets"),
    cache_dir: Path = typer.Option(DEFAULT_CACHE, "--cache-dir"),
    metadata_out: Path = typer.Option(DEFAULT_META, "--metadata-out"),
    out_assoc: Path = typer.Option(DEFAULT_OUT_ASSOC, "--out-assoc"),
    out_manifest: Path = typer.Option(DEFAULT_OUT_MANIFEST, "--out-manifest"),
    out_manual: Path = typer.Option(DEFAULT_OUT_MANUAL, "--out-manual"),
    summary_md: Path = typer.Option(DEFAULT_SUMMARY, "--summary-md"),
    panel_assembly: str = typer.Option("GRCh38", "--panel-assembly"),
) -> None:
    """Run the December eQTL Catalogue panel × brain+blood GTEx-ge query."""
    started = datetime.now(UTC).isoformat()
    frame = _load_panel(panel)

    manual_rows: list[dict[str, str]] = []
    query_rows: list[dict[str, Any]] = []
    for row in frame.iter_rows(named=True):
        reason = _manual_reason(str(row["ref"]), str(row["alt"]))
        if reason is not None:
            manual_rows.append(
                {
                    "rsid": str(row["rsid"]),
                    "chrom": str(row["chrom"]),
                    "pos": str(row["pos"]),
                    "ref": str(row["ref"]),
                    "alt": str(row["alt"]),
                    "gene_symbol": str(row.get("gene_symbol") or ""),
                    "reason": reason,
                }
            )
        else:
            query_rows.append(row)

    out_manual.parent.mkdir(parents=True, exist_ok=True)
    (
        pl.DataFrame(manual_rows).write_csv(out_manual)
        if manual_rows
        else out_manual.write_text("rsid,chrom,pos,ref,alt,gene_symbol,reason\n", encoding="utf-8")
    )

    client = EqtlTabixClient(cache_dir=cache_dir, max_retries=4)
    client.check_assembly(panel_assembly)

    if not metadata_out.is_file():
        typer.echo(f"Downloading metadata to {metadata_out}")
        download_metadata_r7(metadata_out, client=client)
    else:
        typer.echo(f"Using cached metadata {metadata_out}")

    meta = client.load_metadata_table(metadata_out)
    gtex_ge = client.resolve_gtex_ge_datasets(meta)
    brain_blood = client.brain_and_blood_subset(gtex_ge)
    if len(brain_blood) != EXPECTED_DATASET_N:
        typer.echo(
            f"STOP: brain+blood GTEx-ge count {len(brain_blood)} != {EXPECTED_DATASET_N}",
            err=True,
        )
        raise typer.Exit(code=1)

    locked = (
        pl.read_csv(locked_datasets, separator="\t", infer_schema_length=0)
        .get_column("dataset_id")
        .to_list()
    )
    locked_set = {str(x) for x in locked}
    bb_ids = {d.dataset_id for d in brain_blood}
    if bb_ids != locked_set:
        typer.echo(
            "STOP: brain+blood GTEx-ge ids != locked 14: "
            f"only_bb={sorted(bb_ids - locked_set)} only_locked={sorted(locked_set - bb_ids)}",
            err=True,
        )
        raise typer.Exit(code=1)

    datasets: list[DatasetRef] = brain_blood
    variants = [_to_panel_variant(r) for r in query_rows]
    header = client.fetch_header(datasets[0])
    for d in datasets[1:]:
        client.fetch_header(d)

    association_rows: list[dict[str, Any]] = []
    pair_records: list[dict[str, Any]] = []
    failed_variant_ids: set[str] = set()
    processed_variant_ids: set[str] = set()

    for variant in variants:
        variant_had_error = False
        for dataset in datasets:
            result = client.query_pair(
                variant=variant,
                dataset=dataset,
                header=client._headers_by_dataset.get(dataset.dataset_id, header),
            )
            parsed: list[dict[str, Any]] = []
            if result.status == "returned":
                parsed = client.parse_tabix_rows(
                    header=result.header or header,
                    body=result.body,
                    variant=variant,
                    dataset=dataset,
                )
            pair_records.append(
                {
                    "dataset_id": result.dataset_id,
                    "rsid": result.rsid,
                    "status": result.status,
                    "cache_hit": result.cache_hit,
                    "attempts": result.attempts,
                    "error": result.error or "",
                    "n_rows": len(parsed),
                }
            )
            if result.status == "error":
                variant_had_error = True
                # Never treat network/HTTP failure as empty/zero success.
                typer.echo(
                    f"ERROR {dataset.dataset_id} × {variant.rsid}: {result.error}",
                    err=True,
                )
            else:
                association_rows.extend(parsed)
        if variant_had_error:
            failed_variant_ids.add(variant.rsid)
        else:
            processed_variant_ids.add(variant.rsid)

    association_rows = client.apply_bh_within_query(association_rows)
    host_by_rsid = {str(r["rsid"]): str(r.get("gene_symbol") or "") for r in query_rows}
    host_by_rsid.update({m["rsid"]: m["gene_symbol"] for m in manual_rows})
    counts = summarize_significant_counts(association_rows, host_gene_by_rsid=host_by_rsid)
    # Alias required overnight count name.
    counts["n_host_genes"] = counts["n_host_genes_of_significant_variants"]

    out_assoc.parent.mkdir(parents=True, exist_ok=True)
    if association_rows:
        frame_out = pl.DataFrame(association_rows)
        cols = [c for c in ASSOCIATION_COLUMNS if c in frame_out.columns]
        frame_out.select(cols).write_csv(out_assoc)
    else:
        out_assoc.write_text(",".join(ASSOCIATION_COLUMNS) + "\n", encoding="utf-8")

    n_manual = len(manual_rows)
    n_processed = len(processed_variant_ids)
    n_failed = len(failed_variant_ids)
    n_input = frame.height
    assert_ok = n_processed + n_manual + n_failed == n_input

    finished = datetime.now(UTC).isoformat()
    manifest: dict[str, Any] = {
        "started_utc": started,
        "finished_utc": finished,
        "panel": str(panel),
        "panel_n": n_input,
        "metadata_url": METADATA_R7_URL,
        "metadata_path": str(metadata_out),
        "resource_assembly": RESOURCE_ASSEMBLY,
        "gtex_ge_n": len(gtex_ge),
        "brain_blood_n": len(datasets),
        "dataset_ids": [d.dataset_id for d in datasets],
        "rate_limit_s": 2.0,
        "cache_dir": str(cache_dir),
        "n_manual_resolution": n_manual,
        "manual_rsids": [m["rsid"] for m in manual_rows],
        "n_processed_variants": n_processed,
        "n_failed_variants": n_failed,
        "failed_rsids": sorted(failed_variant_ids),
        "assert_processed_plus_manual_plus_failed_eq_input": assert_ok,
        "assert_values": {
            "n_processed": n_processed,
            "n_manual_resolution": n_manual,
            "n_failed": n_failed,
            "n_input": n_input,
        },
        "pair_n": len(pair_records),
        "pair_status_counts": {
            s: sum(1 for p in pair_records if p["status"] == s)
            for s in ("returned", "no data", "error")
        },
        "pair_cache_hits": sum(1 for p in pair_records if p["cache_hit"]),
        "failed_pairs": [p for p in pair_records if p["status"] == "error"],
        "counts": counts,
        "outputs": {
            "associations": str(out_assoc),
            "manual_resolution": str(out_manual),
            "manifest": str(out_manifest),
            "summary_md": str(summary_md),
        },
    }
    out_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    summary = f"""# eQTL Catalogue December run summary

**Status:** {"DONE" if assert_ok and n_failed == 0 else "PARTIAL"}
**When (UTC):** {started} → {finished}
**Client:** this-branch `EqtlTabixClient` (FTP HTTP mirror; ≥2s rate limit; disk cache)

## Inputs

| Item | Value |
|------|-------|
| Panel | `{panel}` |
| Panel rows | {n_input} (INPUT_MANIFEST expects {EXPECTED_PANEL_N}) |
| Metadata | r7 `{METADATA_R7_URL}` |
| GTEx ge (metadata) | {len(gtex_ge)} |
| Brain+blood GTEx ge | {len(datasets)} (must equal locked 14) |
| Locked list | `{locked_datasets}` |

## Variant disposition

| Bucket | n | Note |
|--------|---|------|
| Manual resolution | {n_manual} | non-biallelic / A-T or C-G strand ambiguity → `{out_manual.name}` |
| Processed (all pairs non-error) | {n_processed} | queried across {len(datasets)} datasets |
| Failed (any pair error) | {n_failed} | error text in manifest `failed_pairs` |
| Assert `processed + manual + failed == input` | {n_processed} + {n_manual} + {n_failed} == {n_input} → **{assert_ok}** |

Manual rsids: {", ".join(m["rsid"] + " (" + m["reason"] + ")" for m in manual_rows) or "(none)"}

## Pair outcomes

| Status | n |
|--------|---|
| returned | {manifest["pair_status_counts"]["returned"]} |
| no data | {manifest["pair_status_counts"]["no data"]} |
| error | {manifest["pair_status_counts"]["error"]} |
| cache hits | {manifest["pair_cache_hits"]} / {len(pair_records)} |

## Counts (within-query BH on returned association rows only)

| Count | Value |
|-------|-------|
| n_significant_variants | {counts["n_significant_variants"]} |
| n_host_genes | {counts["n_host_genes"]} |
| n_distinct_egenes | {counts["n_distinct_egenes"]} |
| fdr_threshold | {counts["fdr_threshold"]} |
| fdr_scope | {counts["fdr_scope"]} |

Association rows written: `{out_assoc}` (not committed).
Manifest: `{out_manifest}` (not committed).

No biology interpretation.
"""
    summary_md.parent.mkdir(parents=True, exist_ok=True)
    summary_md.write_text(summary, encoding="utf-8")
    typer.echo(json.dumps({"assert_ok": assert_ok, "counts": counts}, indent=2))
    if not assert_ok or n_failed:
        raise typer.Exit(code=2)


if __name__ == "__main__":
    typer.run(main)
