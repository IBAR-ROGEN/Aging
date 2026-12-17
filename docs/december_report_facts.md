# December report facts

Worktree: `/Users/mityatoren/code/rogen-overnight` (`overnight/2026-12-17`).  
Original checkout (read-only for gitignored outputs): `/Users/mityatoren/code/rogen_aging`.  
Sources named per fact. Numbers copied as written. No interpretation.

## Tests (session milestones)

| When | Command | Result | Source |
|------|---------|--------|--------|
| T9 facts authorship | `uv run pytest -q` | 261 passed, 5 skipped, 3 warnings | this file (earlier) |
| U10 | `uv run pytest -q -rs` | **272 passed, 5 skipped** | `docs/overnight_run_report.md` |
| V8 | `uv run pytest -q -rs` | **277 passed, 5 skipped** | `docs/overnight_run_report.md` |
| X8 | `uv run pytest -q -rs` | **283 passed, 4 skipped** | `docs/overnight_run_report.md` (Zhou skip inactive with `data/dryrun` symlink) |
| Y9 | `uv run pytest -q -rs` | **291 passed, 4 skipped, 3 warnings** | `docs/overnight_run_report.md` |

Historical five skip reasons (U5/V6): samtools×2; pod5 unscanned fixture; Zhou manifest missing; `snps_validated.csv` missing. Y4 added pysam synthetic BAM tests without removing samtools skips (`docs/skipped_tests.md`).

---

## Curation

**Status + stop reason (from recording file):** stopped — `No allowed values documented in PENDING_ALLELES.md or the curation file's own documentation.` (`/Users/mityatoren/code/rogen_aging/outputs/provenance.json` → `validator.stop_reason`; same string in `data/curation/validate_longevity_allele_direction_provenance.json` when present)

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/provenance.json` | `validator.reported`: `complete=0/47 incomplete=47/47 palindromic_variants=3`; `validator.exit_code`: 1; `merge.completed_rows_merged`: 0; `merge.studied_alleles_filled`: 0; `merge.pre_rows`: 47; `merge.post_rows`: 47 |
| `/Users/mityatoren/code/rogen_aging/outputs/run_counts.json` | `worksheet_rows`: 47; `panel_rows`: 47; `rows_complete`: 0; `rows_incomplete`: 47; `rows_strand_flag`: 3; `rows_multi_allelic_not_selected`: 4; `rows_needs_manual_resolution`: 47; `rows_label_diff`: 47; `gwas_lookup_rows`: 141; `counted_at_utc`: `2026-12-16T12:36:32Z` |
| `docs/allele_direction_status.md` (this branch) | Curation rows 47; non-empty allele 0; non-empty pmid 0; other-branch worklist rows 74; validator ready 0; PubMed esummary 4/4 `pmid_check` |
| `INPUT_MANIFEST.md` | `data/curation/longevity_allele_direction.csv` 1,358 bytes; 47 × 7 |
| `outputs/allele_direction_packets/index.csv` (X1; gitignored) | 47 rows; PubMed status `has_candidates=10`, `no_candidates_found=37`, `lookup_failed=0`; `strand_flag=needs_human_strand_check` on 3 |
| `outputs/allele_direction_packets/index.csv` (Y2 second pass; gitignored) | Same 47 rows; `lead_status` `has_leads=25`, `no_leads_found=22`, `lookup_failed=0`; zero leads from all three sources (PubMed+Europe PMC+GWAS Catalog) = **22**; curation allele/comparison/source_pmid still empty (R14) |
| `docs/allele_direction_packets_README.md` | Pass 1 PubMed; pass 2 Europe PMC OA + GWAS Catalog v2; GWAS effect alleles labelled secondary only |

---

## Long-read methylation

**Status:** merge QC and comparison summary present on original checkout (gitignored outputs)

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/merge_qc.json` | `chromosome_order_matches_fai`: true; `fai_contig_count`: 195; `haplotypes.hap1.n_rows`: 55009633; `hap2.n_rows`: 54613231; `totals_check.coverage_mismatch_count`: 0; `n_5mc_mismatch_count`: 0; `n_5hmc_mismatch_count`: 0; `pooled_file_used_as_result`: false |
| `/Users/mityatoren/code/rogen_aging/outputs/longread_vs_bisulfite_summary.md` | Depth threshold: 10; All shared CpGs: n 27578816, Pearson r 0.977356, Spearman rho 0.946576, Mean absolute difference 0.051579; Clock CpGs: n 7908, Pearson r 0.978443, Spearman rho 0.932566, Mean absolute difference 0.050021; Clock probes in the model: 8000; Clock CpGs covered by long reads (depth >= 10): 7931; by bisulfite: 7967; by both: 7908; Totals-check coverage mismatches: 0; Feature count: 8000; Nonzero ElasticNet coefficients: 2314; FASTA index contigs: 195 |
| `docs/pool_bedmethyl_dryrun_compare.md` | SAMPLE size 747861972 bytes; overnight byte re-merge **not comparable**; prior QC coverage_mismatch_count 0 |
| `docs/pool_bedmethyl_dryrun_compare.md` (V2) | Lex default: both poolers rows_out **58045404**; decompressed SHA-256 identical `ca3d1e2c…4646`; coverage_mismatch_count **0** |
| `docs/longread_vs_bisulfite_reproduction.md` (X5) | Re-run exit 0; `diff` vs prior summary empty; all n=27578816 r=0.977356; clock n=7908 r=0.978443 |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | Recovered on this branch from `origin/chore/sept-followup-to-main` @ `82623fd` |
| `scripts/clock/pool_bedmethyl_haplotypes.py` | Re-implementation labeled in docstring; unit tests 3 passed; `--contig-order` lex default / fai opt-in |

---

## eQTL

**Earlier REST Dec run (original checkout):** stopped — `The eQTL Catalogue REST API returned HTTP 410 on four requests (backoff 2s, 4s, 8s) at 2026-12-16T12:58:19Z. Body: This API is no longer available. No variant queries were sent. Association tables were not written.` (`/Users/mityatoren/code/rogen_aging/outputs/eqtl_run_manifest.json`)

**Overnight tabix December run (V5) + Y1 audit:** completed; assertion PASS.

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/eqtl_run_manifest.json` | Earlier REST: `run_status`: `stopped`; `dataset_list_resolved`: false; `dataset_ids`: `[]`; four HTTP attempts each `http_status`: 410 |
| `docs/eqtl_smoke_test.md` (this branch, tabix client) | GTEx ge datasets from metadata: 49; brain+blood vs locked 14: exact match; smoke 3 variants × 2 datasets; all pair_status `returned`; after within-query BH: `n_significant_variants` 0; `n_host_genes_of_significant_variants` 0; `n_distinct_egenes` 0 |
| `src/rogen_aging/eqtl/client.py` | `EqtlTabixClient` present on this branch |
| `outputs/eqtl_run_manifest.json` (V5; gitignored) | Panel 47; datasets 14; processed 44; manual 3; failed 0; assert 44+3+0=47; pairs returned 610 / no data 6 / error 0; counts n_significant_variants=**12**, n_host_genes=**11**, n_distinct_egenes=**29** |
| `docs/eqtl_run_summary.md` | Same disposition and three counts; “12/11/29” = those three FDR counts |
| `docs/eqtl_run_audit.md` (Y1) | Recomputed from files: assertion **PASS**; unaccounted []; failed pairs 0; all 14 dataset ids in r7 metadata; correction scope within-query BH on returned rows only |

---

## mtDNA

**Status + stop reason:** stopped — public validation samples CSV absent (`/Users/mityatoren/code/rogen_aging/outputs/mt_provenance.json` → `stopped`: true; `concordance`: null)

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/mt_provenance.json` | `chrm_length_assertion.asserted_bp`: 16569; `pass`: true; `numt.status`: `absent`; `note_observed`: `NUMT filtering not applied`; `thresholds.min_depth`: 10; `min_vaf`: 0.05; `contig_name`: `chrM` |
| Original `.fai` line (this session) | `chrM	16569	3132390908	70	71` |
| `docs/mtdna_validation_samples_REQUEST.md` | Public sample count available: 0; concordance not run |

---

## UK Biobank

**Status:** Stage 2 not run (`/Users/mityatoren/code/rogen_aging/outputs/ukb_cost_estimate.md`)

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/ukb_cost_estimate.md` | Stage 2 was not run; no cost figure; analysis/access/cost-log protocols described as missing at estimate authorship |
| `docs/overnight_stops/T4_STOP.md` | Protocol trio on `origin/docs/ukb-rap-protocols` @ `9833998`; not duplicated on overnight branch |
| `docs/UKB_POLICY_CHECKLIST.md` | Present; AMS Git Audit Tool not in repository |
| PR #12 (GitHub API this session) | `merged=true`; merge commit `ba35054207a378af6e37a0767c3cf08aeca9d025`; `merged_at=2026-12-16T16:19:04Z` |

---

## Extraction benchmark

**Status + stop reason:** Stopped. Complete, validated gold rows cover 0 papers, which is under 20. (`/Users/mityatoren/code/rogen_aging/outputs/benchmark_report.md`)

| Source | Fact |
|--------|------|
| `/Users/mityatoren/code/rogen_aging/outputs/benchmark_report.md` | Gold table rows 47; complete validated rows 0; distinct papers 0; zero model calls; `scripts/benchmark_llm_extraction.py` was not written |

---

## Software engineering

| Source | Fact |
|--------|------|
| `docs/local_edits_report.md` | Original checkout unstaged/untracked tracked-path changes: none; AMS tool not found / not run; samtools not installed |
| `docs/where_is_what.md` | Locations of prior branch work for UKB protocols, EqtlTabixClient, allele-direction worklist, mtDNA request, `pool_wf_mods_bedmethyl.py` |
| `uv run pytest -q` (this facts run) | 261 passed, 5 skipped, 3 warnings |
| Skips (from earlier `pytest -q -rs` this session) | `samtools is not installed` (2); `pod5 is installed; this fixture only covers the unscanned path` (1); `Zhou manifest download is not in data/dryrun` (1); `snps_validated.csv missing` (1) |

---

## Not produced (section 1 expected outputs still missing on worktree HEAD and original paths checked)

Copied as **Not produced** when absent under both worktree and original checkout unless noted:

- `outputs/eqtl_associations.csv` — Not produced
- `outputs/eqtl_status_per_row.csv` — Not produced
- `outputs/haplogroup_concordance.csv` — Not produced
- `outputs/mtcn_estimates.csv` — Not produced
- `outputs/mt_calls/` — Not produced
- `outputs/ukb_field_check.csv` — Not produced
- `outputs/ukb_cost_log.csv` — Not produced (exists on `origin/docs/ukb-rap-protocols` only)
- `docs/UKB_ANALYSIS_PROTOCOL.md` / `docs/UKB_RAP_ACCESS_PROTOCOL.md` / `docs/UKB_COST_LOG_PROTOCOL.md` — Not on overnight HEAD (present on `origin/docs/ukb-rap-protocols`)
- `scripts/benchmark_llm_extraction.py` — Not produced
- `data/external/mtdna_validation_samples.csv` — Not produced
- `data/external/mtdna/numt_mask.bed` — Not produced
- `data/external/Human.MitoCarta3.0.xlsx` — Not produced
- `data/methylation/HM450_probe_annotation.csv` — Not produced
- `outputs/allele_direction_worklist.csv` — Not on overnight HEAD (present on `origin/feature/allele-direction-worklist`)
- `outputs/allele_direction_validator_report.json` — Not on overnight HEAD (present on that feature branch)
- `pyaging_data/` clock files (horvath2013, hannum) — Not verified present in this pass (section 1 listed absent)
