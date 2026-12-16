# eQTL Catalogue tabix smoke test

**When:** 2026-12-17 Asia/Jerusalem  
**Command:** `uv run python scripts/eqtl/smoke_eqtl_tabix.py --cache-dir /tmp/eqtl_smoke_cache --metadata-out /tmp/eqtl_smoke_cache/dataset_metadata_r7.tsv --n-variants 3 --n-datasets 2`  
**Worktree:** `/Users/mityatoren/code/rogen-overnight` branch `overnight/2026-12-17`  
**Full panel:** not run.

## Environment

- `ftp.ebi.ac.uk` reachable over HTTP (index fetch status 200 earlier in session).
- CLI `tabix`: not found; queries use `pysam` tabix.
- Metadata: release-7 `dataset_metadata_r7.tsv` via GitHub raw URL in client (759 lines; 75969 bytes). HTTPS used certifi CA bundle.
- Resource assembly constant: `GRCh38` (metadata has no assembly column; Columns.md).
- Panel assembly check: `GRCh38` (no stop).

## GTEx `quant_method=ge` vs earlier 14

Source earlier-14 list: `analysis/eqtl/eqtl_datasets_used.tsv` (14 dataset_id rows).

| Metric | Value (from smoke stdout) |
|--------|---------------------------|
| GTEx ge datasets from metadata | 49 |
| Locked earlier-run list | 14 |
| Brain + whole-blood GTEx ge | 14 |
| In locked but not GTEx-ge | `[]` |
| Brain+blood vs locked symmetric diff | `[]` (exact match) |
| In GTEx-ge but not locked | 35 ids (non–brain/blood tissues) |

## Smoke datasets (first 2 of brain+blood / locked order)

- `QTD000146` brain (amygdala) — `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000146/QTD000146.all.tsv.gz`
- `QTD000151` brain (anterior cingulate cortex) — `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000151/QTD000151.all.tsv.gz`

## Smoke variants (first 3 panel rows)

From `data/processed/variants_47_input_v2.csv`:

- `rs2032563` 1:7741228 G/A host=CAMTA1
- `rs1468772` 1:156146697 T/G host=SEMA4A
- `rs17044026` 1:216827772 C/A host=ESRRG

## Real sumstats header (printed before parse)

```text
molecular_trait_id	chromosome	position	ref	alt	variant	ma_samples	maf	pvalue	beta	se	type	ac	an	r2	molecular_trait_object_id	gene_id	median_tpm	rsid
```

## Pair outcomes

All 6 pairs: `pair_status=returned`, `cache_hit=False`, `attempts=1` (no `query failed` in this smoke).

Per-allele status tallies from smoke stdout (`status allele=...` lines): `significant` 2; `no significant association` 4; `allele not represented in resource` 6.

## Counts after within-query BH on returned smoke rows only

```json
{
  "n_significant_variants": 0,
  "n_host_genes_of_significant_variants": 0,
  "n_distinct_egenes": 0,
  "n_cis_significant_rows": 0,
  "fdr_threshold": 0.05,
  "fdr_scope": "within-query Benjamini-Hochberg on returned rows only"
}
```

Note: two allele×dataset cells were labelled `significant` by `variant_allele_status` before the smoke-wide BH recompute; after BH on the full returned set, `n_significant_variants` is 0 at FDR 0.05. Numbers copied from command stdout; no rounding.

## Unit tests

`uv run pytest -q tests/test_eqtl_tabix_client.py tests/test_query_eqtl_catalogue.py` → **15 passed**.
