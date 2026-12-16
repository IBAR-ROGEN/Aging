# December report facts

Checkout: `/Users/mityatoren/code/rogen_aging`.  
Sources named per fact. Numbers copied as written. No interpretation.

## Tests (fresh run)

- Command: `uv run pytest -q`
- Date (Asia/Jerusalem): `2026-12-16 23:36:22 Asia/Jerusalem`
- Result line: `249 passed, 3 skipped, 3 warnings in 30.90s`
- Exit code: `0`
- Prior inventory collection (`INPUT_MANIFEST.md` §4): `uv run pytest --collect-only -q` collected **247** tests (tests were not run in that pass).

---

## Curation

**Status:** stopped

| Source | Fact |
|---|---|
| `data/curation/validate_longevity_allele_direction_provenance.json` | `n_complete`: 0; `n_incomplete`: 47; `expected_n_rows`: 47; `stop_reason`: `No allowed values documented in PENDING_ALLELES.md or the curation file's own documentation.` |
| `outputs/provenance.json` | Validator `reported`: `complete=0/47 incomplete=47/47 palindromic_variants=3`; same `stop_reason`; `merge.completed_rows_merged`: 0; `merge.studied_alleles_filled`: 0; `merge.pre_rows`: 47; `merge.post_rows`: 47 |
| `outputs/run_counts.json` | `worksheet_rows`: 47; `panel_rows`: 47; `rows_complete`: 0; `rows_incomplete`: 47; `rows_strand_flag`: 3; `rows_multi_allelic_not_selected`: 4; `rows_needs_manual_resolution`: 47; `rows_label_diff`: 47; `gwas_lookup_rows`: 141; `counted_at_utc`: `2026-12-16T12:36:32Z` |
| `INPUT_MANIFEST.md` §5 | `data/curation/longevity_allele_direction.csv`: 1,358 bytes; 47 × 7; `longevity_associated_allele`, `comparison`, `source_pmid`, and `population` empty on all 47 rows; `notes` non-empty on 2 rows |
| `INPUT_MANIFEST.md` §5 | `data/processed/variants_47_input_v2.csv`: 4,519 bytes; 47 × 9 |
| Agent store `internal/allele-direction-worklist.md` | Before/after filled allele: 0 / 0; filled PMID: 0 / 0; Ready for validator: **0 / 74**; worklist deliverables named under `/agent/repos/Aging/outputs/allele_direction_*` |

**Stop reason (copied):** `No allowed values documented in PENDING_ALLELES.md or the curation file's own documentation.` (`data/curation/validate_longevity_allele_direction_provenance.json`; also `outputs/provenance.json`)

---

## Long-read methylation

**Status:** done

| Source | Fact |
|---|---|
| `outputs/merge_qc.json` | `chromosome_order_matches_fai`: true; `fai_contig_count`: 195; haplotypes `hap1.n_rows`: 55009633; `hap2.n_rows`: 54613231; `ungrouped.n_rows`: 27257245; `totals_check.coverage_mismatch_count`: 0; `n_5mc_mismatch_count`: 0; `n_5hmc_mismatch_count`: 0; `sites_checked`: 29022702; `pooled_file_used_as_result`: false |
| `outputs/longread_vs_bisulfite_summary.md` | Depth threshold: 10; All shared CpGs: n CpGs 27578816, Pearson r 0.977356, Spearman rho 0.946576, Mean absolute difference 0.051579; Clock CpGs: n CpGs 7908, Pearson r 0.978443, Spearman rho 0.932566, Mean absolute difference 0.050021; Clock probes in the model: 8000; Clock CpGs covered by long reads (depth >= 10): 7931; by bisulfite: 7967; by both: 7908; Totals-check coverage mismatches: 0; Feature count: 8000; Nonzero ElasticNet coefficients: 2314; FASTA index contigs: 195 |
| `analysis/dryrun/hg002_ont_methylation_metrics.json` | Each of `all_cpgs`, `hm450`, `hannum_nonzero` has `min_depth`: 10; `all_cpgs.n_cpgs`: 80896; `hm450.n_cpgs`: 653; `hannum_nonzero.n_cpgs`: 4 |
| `INPUT_MANIFEST.md` §5 | Zhou HM450 manifest `data/dryrun/reference/HM450.hg38.manifest.tsv.gz`: 28,881,309 bytes; 485,577 × 57 |
| `docs/local_edits_report.md` | PR #12 clock/bisulfite: `compare_longread_vs_bisulfite.py` +740/−0; `merge_haplotype_bedmethyl.py` +638/−0; `ont_vs_bisulfite_genomewide.py` +92/−16; `tests/test_bismark_cov_reader.py` +63/−0 |

---

## eQTL

**Status:** stopped (REST Catalogue list for Dec live query)

| Source | Fact |
|---|---|
| `outputs/eqtl_run_manifest.json` | `run_status`: `stopped`; `dataset_list_resolved`: false; `dataset_ids`: []; `association_rows_written`: 0; four HTTP attempts each `http_status`: 410 |
| `outputs/eqtl_run_manifest.json` | `stop_reason`: `The eQTL Catalogue REST API returned HTTP 410 on four requests (backoff 2s, 4s, 8s) at 2026-12-16T12:58:19Z. Body: This API is no longer available. No variant queries were sent. Association tables were not written.` |
| `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_1.json` | `http_status`: 410; `body`: `This API is no longer available. See the eQTL data access documentation: https://www.ebi.ac.uk/eqtl/Data_access/` |
| `INPUT_MANIFEST.md` §5 | `results/eqtl_associations_full.csv`: 221,152 bytes; 1,650 × 14 (on disk; not written by the Dec REST stop) |
| `INPUT_MANIFEST.md` §5 | `analysis/eqtl/eqtl_datasets_used.tsv`: 151 bytes; 14 × 1 |
| `INPUT_MANIFEST.md` §6 | Absent: `analysis/eqtl/eqtl_datasets_used_with_qts.tsv`; `data/cache/eqtl_catalogue/` |
| Agent store `internal/eqtl-tabix-smoke.md` | Smoke: 3 panel variants × 2 GTEx ge datasets; GTEx `quant_method=ge` from metadata: **49** datasets; `locked_n=14`; smoke counts: `n_significant_variants`: 0; `n_host_genes_of_significant_variants`: 0; `n_distinct_egenes`: 0; `n_cis_significant_rows`: 0; `fdr_threshold`: 0.05; final line: `STOP: smoke complete. Do not run full panel in this step.` |

**Stop reason (copied):** `The eQTL Catalogue REST API returned HTTP 410 on four requests (backoff 2s, 4s, 8s) at 2026-12-16T12:58:19Z. Body: This API is no longer available. No variant queries were sent. Association tables were not written.` (`outputs/eqtl_run_manifest.json`)

---

## mtDNA

**Status:** stopped

| Source | Fact |
|---|---|
| `outputs/mt_provenance.json` | `stopped`: true; `call_rows_written`: false; `concordance`: null |
| `outputs/mt_provenance.json` | `stop_reason`: `The public test sample list with known haplogroups is not on disk. Both mtDNA scripts default to data/external/mtdna_validation_samples.csv. load_samples in extract_and_call_mtdna.py raises 'STOP: missing samples CSV: /Users/mityatoren/code/rogen_aging/data/external/mtdna_validation_samples.csv'. load_samples in estimate_mtdna_copy_number.py raises 'MISSING INPUT: /Users/mityatoren/code/rogen_aging/data/external/mtdna_validation_samples.csv'. No other file in the checkout contains a published_haplogroup column. Calling, haplogroup concordance, and copy-number estimation were not run. No stub sample CSV was created and no data were downloaded.` |
| `outputs/mt_provenance.json` | `thresholds.min_depth`: 10; `min_vaf`: 0.05; `contig_name`: `chrM`; `chrm_length_assertion.asserted_bp`: 16569; `index_length_bp`: 16569; `sequence_length_bp`: 16569; `pass`: true; `numt.status`: `absent`; `note_observed`: `NUMT filtering not applied` |
| `config/mtdna_calling.yaml` | `min_depth`: 10; `min_vaf`: 0.05; `contig_name`: `chrM`; `haplogrep.tree`: `phylotree-fu-rcrs@1.2`; `numt_mask`: `data/external/mtdna/numt_mask.bed` |
| `INPUT_MANIFEST.md` §5–6 | `analysis/mtdna/`: directory, 0 files; missing `data/external/mtdna_validation_samples.csv`; missing `data/external/mtdna/numt_mask.bed` |
| Agent store `internal/mtdna-validation-inventory.md` | Outcome: No usable haplogroup+citation+accession table → wrote `outputs/mtdna_validation_samples_REQUEST.md` and **stopped**; public sample count = 0 (&lt; 10); chrM length **ASSERT_OK = 16569** |

**Stop reason (copied):** see `stop_reason` in `outputs/mt_provenance.json` (quoted above).

---

## UK Biobank

**Status:** stopped

| Source | Fact |
|---|---|
| `outputs/ukb_cost_estimate.md` | `Stage 2 was not run. No cost figure is given here, because this checkout has no cost-logging or billing rules to apply.` |
| `outputs/ukb_cost_estimate.md` | `No analysis protocol is on disk.`; `Missing. No RAP access protocol is on disk`; `Missing. No cost-log module, billing table, or per-query cost rule is on disk.`; `outputs/ukb_field_check.csv` was not written; `outputs/ukb_cost_log.csv` was not written; `Not run. No extraction was started. No association was computed.` |
| `docs/local_edits_report.md` | AMS Git Audit Tool: **Not found as a runnable tool in this repository.**; `docs/UKB_POLICY_CHECKLIST.md` states it must be run from the AMS portal; tool was **not** run |
| `outputs/december_activity_timeline.md` | 2026-12-06 commits on `docs/ukb-policy-alignment` include UKB policy/checklist/compliance files (e.g. `80121a4`, `41348b2`, `a466111`) |
| Agent store `internal/ukb-rap-protocols.md` | Documents-only protocols on branch `docs/ukb-rap-protocols`; this checkout: `docs/UKB_ANALYSIS_PROTOCOL.md`, `docs/UKB_RAP_ACCESS_PROTOCOL.md`, `docs/UKB_COST_LOG_PROTOCOL.md` absent |

**Stop reason (copied):** No analysis protocol / RAP access protocol / cost-logging on disk; Stage 2 not run (`outputs/ukb_cost_estimate.md`). AMS tool not in repository (`docs/local_edits_report.md`).

---

## Extraction benchmark

**Status:** stopped

| Source | Fact |
|---|---|
| `outputs/benchmark_report.md` | `Stopped. Complete, validated gold rows cover 0 papers, which is under 20. A benchmark this small cannot support a claim. No model was called.` |
| `outputs/benchmark_report.md` | Gold table rows: 47; Bytes: 1,358; SHA-256: `90e140dd65055d441bd0a84f09e0783e4a3e26cfa53d37e4f260f5fa4afa8ac8`; Complete validated rows: **0**; Distinct papers: **0**; Zero model calls; `scripts/benchmark_llm_extraction.py` was not written |
| `outputs/benchmark_report.md` | Validator printed `complete=0/47` and `incomplete=47/47` |

**Stop reason (copied):** `Complete, validated gold rows cover 0 papers, which is under 20.` (`outputs/benchmark_report.md`)

---

## Software engineering

**Status:** done (pytest / inventory / local clock inventory); AMS audit stopped

| Source | Fact |
|---|---|
| Fresh `uv run pytest -q` (this session) | Date Asia/Jerusalem `2026-12-16 23:36:22`; `249 passed, 3 skipped, 3 warnings in 30.90s`; exit 0 |
| `docs/local_edits_report.md` | Prior `uv run pytest -q -rs`: `249 passed, 3 skipped, 3 warnings` in 33.17s (exit 0); skips: `samtools is not installed` (2 tests); `pod5 is installed; this fixture only covers the unscanned path` (1 test); samtools: **No** |
| `INPUT_MANIFEST.md` §1–4 | Inventory on 2026-12-16; collect-only **247** tests; git status before write: modified 0, untracked 0 |
| `docs/local_edits_report.md` | Branch at report time: `fix/ci-omitted-tests-mypy` @ `0004bb4`; no unstaged/untracked clock or bisulfite code changes; PR #12 merged (`ba35054`) |
| `outputs/december_activity_timeline.md` | 2026-12-16 commits include `6065ab1` (INPUT_MANIFEST), `1eb9b36` (POD5 repro / intake tests / branch_status), `9447ccb` (CI uv for UKB audit), `6cef0dc` (Bismark stream / long-read tooling) |
| Agent store `docs/december-2026-technical-report.md` | After CI fix: GitHub Actions on `9447ccb` **9/9 success** (number as written there) |

**Stop reason (AMS only, copied):** AMS Git Audit Tool not found in repository; not run (`docs/local_edits_report.md`).

---

## Not produced

Expected outputs named by Dec stop/status files or `INPUT_MANIFEST.md` §6 that are absent on this checkout:

| Path / item | Named by |
|---|---|
| `outputs/eqtl_associations.csv` | `outputs/eqtl_run_manifest.json` (association tables not written); Agent store Dec technical report §3 |
| `outputs/eqtl_status_per_row.csv` | Agent store Dec technical report §3 |
| `analysis/eqtl/eqtl_datasets_used_with_qts.tsv` | `INPUT_MANIFEST.md` §6 |
| `data/cache/eqtl_catalogue/` | `INPUT_MANIFEST.md` §6 |
| `data/external/mtdna_validation_samples.csv` | `INPUT_MANIFEST.md` §6; `outputs/mt_provenance.json` |
| `data/external/mtdna/numt_mask.bed` | `INPUT_MANIFEST.md` §6; `config/mtdna_calling.yaml` |
| `outputs/haplogroup_concordance.csv` | Agent store `internal/mtdna-validation-inventory.md`; Dec technical report §3 |
| `outputs/mtcn_estimates.csv` | Agent store Dec technical report §3 |
| `outputs/mt_calls/` | Agent store Dec technical report §2.5 |
| Call / concordance outputs under `analysis/mtdna/` | `INPUT_MANIFEST.md` §5 (`analysis/mtdna/` empty) |
| `outputs/ukb_field_check.csv` | `outputs/ukb_cost_estimate.md` |
| `outputs/ukb_cost_log.csv` | `outputs/ukb_cost_estimate.md` |
| `docs/UKB_ANALYSIS_PROTOCOL.md` | Agent store `internal/ukb-rap-protocols.md` (absent on this checkout) |
| `docs/UKB_RAP_ACCESS_PROTOCOL.md` | Agent store `internal/ukb-rap-protocols.md` (absent on this checkout) |
| `docs/UKB_COST_LOG_PROTOCOL.md` | Agent store `internal/ukb-rap-protocols.md` (absent on this checkout) |
| `scripts/benchmark_llm_extraction.py` | `outputs/benchmark_report.md` |
| `data/external/Human.MitoCarta3.0.xlsx` | `INPUT_MANIFEST.md` §6 |
| `data/methylation/HM450_probe_annotation.csv` | `INPUT_MANIFEST.md` §6 |
| pyaging clock files under `pyaging_data/` for `horvath2013` and `hannum` | `INPUT_MANIFEST.md` §6 (`pyaging_data/` empty) |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | `INPUT_MANIFEST.md` §6 (source absent; `.pyc` only) |
| `outputs/allele_direction_worklist.csv` | Agent store `internal/allele-direction-worklist.md` (not present on this checkout) |
| `outputs/allele_direction_status.json` | Agent store `internal/allele-direction-worklist.md` (not present on this checkout) |
| `outputs/allele_direction_validator_report.json` | Agent store `internal/allele-direction-worklist.md` (not present on this checkout) |
| `outputs/mtdna_validation_samples_REQUEST.md` | Named in Agent store inventory; not present on this checkout |
