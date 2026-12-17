# eQTL Catalogue run integrity audit (Y1)

Audit of the December overnight eQTL run from **on-disk files only**.
No biology interpretation. No allele / direction claims.
Worktree: `/Users/mityatoren/code/rogen-overnight` on `overnight/2026-12-17`.
Audit time (Asia/Jerusalem): 2026-12-17 ~23:30.

## Source files

| File | Role |
|------|------|
| `outputs/eqtl_run_manifest.json` | Run manifest (gitignored) |
| `outputs/eqtl_associations_full.csv` | Association rows (gitignored) |
| `outputs/eqtl_needs_manual_resolution.csv` | Manual-resolution list (gitignored) |
| `data/cache/eqtl_catalogue/` | Per pair `QTD*__rs*.tsv` + `.meta.json` (gitignored) |
| `data/cache/eqtl_catalogue/dataset_metadata_r7.tsv` | Cached r7 metadata |
| `data/processed/variants_47_input_v2.csv` | Input panel |
| `analysis/eqtl/eqtl_datasets_used.tsv` | Locked 14 dataset IDs |
| `docs/eqtl_run_summary.md` | Prior summary |

All of the above were present at audit start (no STOP).

## (b) Recomputed counts

| Metric | Value | How derived |
|--------|------:|-------------|
| Input variants | **47** | `variants_47_input_v2.csv` row count; unique `rsid` = 47 |
| Manual-resolution | **3** | `eqtl_needs_manual_resolution.csv` rows |
| Manual reason counts | strand_ambiguous_AT_or_CG: **3** | column `reason` |
| Manual rsids | rs6435326, rs3811952, rs155979 | same CSV |
| Variants with ≥1 returned dataset result | **44** | unique `canonical_rsid` in associations CSV; also cache metas with status `returned` |
| Failed requests (pair status `error`) | **0** | cache `*.meta.json` status counts; manifest `failed_pairs` = `[]`; `error` text counts empty |
| Failed variants | **0** | no rsid with any pair `error` |
| Processed variants | **44** | queried rsids (input − manual) with zero pair errors |
| Expected dataset×variant pairs | **616** | 44 × 14 |
| Returned pairs | **610** | cache meta `status=returned` |
| No-data pairs | **6** | cache meta `status=no data` |
| Error pairs | **0** | cache meta |
| Cache files | **616** `.tsv` + **616** `.meta.json` | exact match to expected pairs |
| Association rows | **19506** | `eqtl_associations_full.csv` |

### Three separate counts (within-query BH on returned rows)

Recomputed with `rogen_aging.eqtl.stats.summarize_significant_counts` on association CSV dicts, host genes from panel `gene_symbol`, `fdr_bh < 0.05`:

| Count | Value | Manifest |
|-------|------:|---------:|
| `n_significant_variants` | **12** | 12 |
| `n_host_genes` / `n_host_genes_of_significant_variants` | **11** | 11 |
| `n_distinct_egenes` | **29** | 29 |

Correction scope (from manifest + stats helper label): **within-query Benjamini–Hochberg on returned association rows only** (not genome-wide). Significant association rows under that threshold: **61**.

## (c) Assertion

```
n_processed + n_manual + n_failed = n_input
44 + 3 + 0 = 47
```

**PASS** (real numbers from panel + manual CSV + cache metas).

Unaccounted variant ids: **none** (`[]`).

## (d) What “12/11/29” was

From `outputs/eqtl_run_manifest.json` → `counts` and `docs/eqtl_run_summary.md` (V5 / X2):

| Token | Field | Value |
|-------|-------|------:|
| 12 | `n_significant_variants` | 12 |
| 11 | `n_host_genes` | 11 |
| 29 | `n_distinct_egenes` | 29 |

These are the three separate FDR-summary counts, not dates and not panel disposition (44/3/0).

## (e) Failed-request retry

Failed pairs / failed variants: **0**. No resume retry run. Before = after = 0 failed.

## (f) Dataset list

Manifest `dataset_ids` length: **14** (exact).

| dataset_id | In r7 metadata | study_label | quant_method | tissue_label (r7) |
|------------|----------------|-------------|--------------|-------------------|
| QTD000146 | yes | GTEx | ge | brain (amygdala) |
| QTD000151 | yes | GTEx | ge | brain (anterior cingulate cortex) |
| QTD000156 | yes | GTEx | ge | brain (caudate) |
| QTD000161 | yes | GTEx | ge | brain (cerebellum) |
| QTD000166 | yes | GTEx | ge | brain (cerebellum) |
| QTD000171 | yes | GTEx | ge | brain (cortex) |
| QTD000176 | yes | GTEx | ge | brain (DLPFC) |
| QTD000181 | yes | GTEx | ge | brain (hippocampus) |
| QTD000186 | yes | GTEx | ge | brain (hypothalamus) |
| QTD000191 | yes | GTEx | ge | brain (nucleus accumbens) |
| QTD000196 | yes | GTEx | ge | brain (putamen) |
| QTD000201 | yes | GTEx | ge | brain (spinal cord) |
| QTD000206 | yes | GTEx | ge | brain (substantia nigra) |
| QTD000356 | yes | GTEx | ge | blood |

Set equality vs `analysis/eqtl/eqtl_datasets_used.tsv`: **True**.

## Acceptance

- Assertion **PASS** with numbers 44 + 3 + 0 = 47.
- Unaccounted list empty.
- Outputs under `outputs/` and `data/cache/` **not** committed (R6).
