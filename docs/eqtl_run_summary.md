# eQTL Catalogue December run summary

**Status:** DONE
**When (UTC):** 2026-12-17T17:28:36.624749+00:00 → 2026-12-17T18:20:47.657124+00:00
**Client:** this-branch `EqtlTabixClient` (FTP HTTP mirror; ≥2s rate limit; disk cache)

## Inputs

| Item | Value |
|------|-------|
| Panel | `/Users/mityatoren/code/rogen-overnight/data/processed/variants_47_input_v2.csv` |
| Panel rows | 47 (INPUT_MANIFEST expects 47) |
| Metadata | r7 `https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv` |
| GTEx ge (metadata) | 49 |
| Brain+blood GTEx ge | 14 (must equal locked 14) |
| Locked list | `/Users/mityatoren/code/rogen-overnight/analysis/eqtl/eqtl_datasets_used.tsv` |

## Variant disposition

| Bucket | n | Note |
|--------|---|------|
| Manual resolution | 3 | non-biallelic / A-T or C-G strand ambiguity → `eqtl_needs_manual_resolution.csv` |
| Processed (all pairs non-error) | 44 | queried across 14 datasets |
| Failed (any pair error) | 0 | error text in manifest `failed_pairs` |
| Assert `processed + manual + failed == input` | 44 + 3 + 0 == 47 → **True** |

Manual rsids: rs6435326 (strand_ambiguous_AT_or_CG), rs3811952 (strand_ambiguous_AT_or_CG), rs155979 (strand_ambiguous_AT_or_CG)

## Pair outcomes

| Status | n |
|--------|---|
| returned | 610 |
| no data | 6 |
| error | 0 |
| cache hits | 0 / 616 |

## Counts (within-query BH on returned association rows only)

| Count | Value |
|-------|-------|
| n_significant_variants | 12 |
| n_host_genes | 11 |
| n_distinct_egenes | 29 |
| fdr_threshold | 0.05 |
| fdr_scope | within-query Benjamini-Hochberg on returned rows only |

Association rows written: `/Users/mityatoren/code/rogen-overnight/outputs/eqtl_associations_full.csv` (not committed).
Manifest: `/Users/mityatoren/code/rogen-overnight/outputs/eqtl_run_manifest.json` (not committed).

No biology interpretation.
