"""Within-query FDR helpers for eQTL Catalogue association rows."""

from __future__ import annotations

from typing import Any


def benjamini_hochberg(pvalues: list[float | None]) -> list[float | None]:
    """Benjamini–Hochberg q-values for a finite list of p-values.

    ``None`` entries stay ``None`` and are excluded from the ranking. The
    correction is labelled as within-query only (returned rows), never
    genome-wide.
    """
    n = len(pvalues)
    out: list[float | None] = [None] * n
    indexed: list[tuple[int, float]] = []
    for i, p in enumerate(pvalues):
        if p is None:
            continue
        if not (0.0 <= float(p) <= 1.0):
            continue
        indexed.append((i, float(p)))
    m = len(indexed)
    if m == 0:
        return out
    indexed.sort(key=lambda item: item[1])
    prev = 1.0
    ranked: list[tuple[int, float]] = []
    for rank_desc, (idx, p) in enumerate(reversed(indexed), start=0):
        # Process from largest p to smallest so q is monotone non-increasing.
        rank = m - rank_desc  # 1..m
        q = min(prev, p * m / rank)
        prev = q
        ranked.append((idx, q))
    for idx, q in ranked:
        out[idx] = float(min(1.0, q))
    return out


def summarize_significant_counts(
    rows: list[dict[str, Any]],
    *,
    fdr_threshold: float = 0.05,
    host_gene_by_rsid: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Three separate counts for significant association rows.

    Returns:
      - ``n_significant_variants``: distinct ``canonical_rsid`` with any
        ``fdr_bh`` below threshold
      - ``n_host_genes_of_significant_variants``: distinct host genes of those
        variants (from ``host_gene_by_rsid`` when provided)
      - ``n_distinct_egenes``: distinct eGene identifiers among significant rows
      - ``n_cis_significant``: significant rows whose eGene is the variant host
    """
    host_gene_by_rsid = host_gene_by_rsid or {}
    sig_rows = []
    for row in rows:
        fdr = row.get("fdr_bh")
        if fdr is None or fdr == "":
            continue
        try:
            fdr_f = float(fdr)
        except (TypeError, ValueError):
            continue
        if fdr_f < fdr_threshold:
            sig_rows.append(row)

    sig_rsids = {str(r["canonical_rsid"]) for r in sig_rows if r.get("canonical_rsid")}
    host_genes = {
        host_gene_by_rsid[rsid]
        for rsid in sig_rsids
        if rsid in host_gene_by_rsid and host_gene_by_rsid[rsid]
    }
    egenes: set[str] = set()
    n_cis = 0
    for row in sig_rows:
        gene_id = str(row.get("gene_id") or "").strip()
        symbol = str(row.get("egene_symbol") or "").strip()
        egene_key = symbol or gene_id
        if egene_key:
            egenes.add(egene_key)
        rsid = str(row.get("canonical_rsid") or "")
        host = host_gene_by_rsid.get(rsid, "")
        is_cis = _is_cis(
            host, gene_id=gene_id, egene_symbol=symbol, row_flag=row.get("is_cis_to_annotated_gene")
        )
        if is_cis:
            n_cis += 1

    return {
        "n_significant_variants": len(sig_rsids),
        "n_host_genes_of_significant_variants": len(host_genes),
        "n_distinct_egenes": len(egenes),
        "n_cis_significant_rows": n_cis,
        "fdr_threshold": fdr_threshold,
        "fdr_scope": "within-query Benjamini-Hochberg on returned rows only",
    }


def _is_cis(
    host_gene: str,
    *,
    gene_id: str,
    egene_symbol: str,
    row_flag: Any,
) -> bool:
    """True only when the eGene is the variant's own host gene."""
    if row_flag in (True, "true", "True", "TRUE", "1", "Y", "yes"):
        # Trust an already-computed flag only when host is known and matches.
        if not host_gene:
            return False
    host = host_gene.strip().upper()
    if not host:
        return False
    if egene_symbol.strip().upper() == host:
        return True
    if gene_id.strip().upper() == host:
        return True
    return False
