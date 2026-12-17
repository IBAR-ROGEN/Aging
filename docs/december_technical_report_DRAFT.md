# December technical report (DRAFT)

**DRAFT — not reviewed by the author.**

English only. Numbers below are taken only from `docs/december_report_facts.md`
(and the source files named there). Stops are recorded as stops. No success or
trend claims.

Worktree context from the facts sheet: `/Users/mityatoren/code/rogen-overnight`
(`overnight/2026-12-17`); original checkout read-only for gitignored outputs:
`/Users/mityatoren/code/rogen_aging` [`docs/december_report_facts.md`].

---

## Curation

**Status:** stopped — no allowed values documented in `PENDING_ALLELES.md` or the
curation file's own documentation
[`/Users/mityatoren/code/rogen_aging/outputs/provenance.json`].

| Item | Value | Source |
|------|-------|--------|
| Worksheet / panel rows | 47 | `outputs/run_counts.json` |
| Rows complete | 0 | `outputs/run_counts.json` |
| Rows incomplete | 47 | `outputs/run_counts.json` |
| Strand flag rows | 3 | `outputs/run_counts.json` |
| Multi-allelic not selected | 4 | `outputs/run_counts.json` |
| Needs manual resolution | 47 | `outputs/run_counts.json` |
| Label diff rows | 47 | `outputs/run_counts.json` |
| GWAS lookup rows | 141 | `outputs/run_counts.json` |
| Counted at (UTC) | 2026-12-16T12:36:32Z | `outputs/run_counts.json` |
| Validator reported | complete 0/47; incomplete 47/47; palindromic_variants 3 | `outputs/provenance.json` |
| Validator exit code | 1 | `outputs/provenance.json` |
| Merge completed rows / studied alleles filled | 0 / 0 | `outputs/provenance.json` |
| Merge pre/post rows | 47 / 47 | `outputs/provenance.json` |
| Curation file size / shape | 1,358 bytes; 47 × 7 | `INPUT_MANIFEST.md` |
| Non-empty allele / pmid (this branch status doc) | 0 / 0 | `docs/allele_direction_status.md` |
| Other-branch worklist rows / validator ready | 74 / 0 | `docs/allele_direction_status.md` |
| PubMed esummary pmid_check | 4/4 | `docs/allele_direction_status.md` |
| Evidence packets index rows | 47 | `docs/december_report_facts.md` ← `outputs/allele_direction_packets/index.csv` |
| PubMed packet status counts | has_candidates 10; no_candidates_found 37; lookup_failed 0 | `docs/december_report_facts.md` |
| Secondary lead_status counts (Europe PMC + GWAS Catalog pass) | has_leads 25; no_leads_found 22; lookup_failed 0 | `docs/december_report_facts.md` |
| Zero leads from all three sources | 22 | `docs/december_report_facts.md` |
| Strand flag on packets | needs_human_strand_check on 3 | `docs/december_report_facts.md` |
| Allele/direction filled by agents | no (R14; curation columns stay empty) | `docs/december_report_facts.md` |

---

## Long-read methylation

**Status:** merge QC and comparison summary present on the original checkout
(gitignored outputs) [`docs/december_report_facts.md`].

| Item | Value | Source |
|------|-------|--------|
| Chromosome order matches `.fai` | true | `outputs/merge_qc.json` |
| `.fai` contig count | 195 | `outputs/merge_qc.json` |
| Haplotype 1 / 2 row counts | 55009633 / 54613231 | `outputs/merge_qc.json` |
| Coverage mismatch count | 0 | `outputs/merge_qc.json` |
| 5mC / 5hmC mismatch counts | 0 / 0 | `outputs/merge_qc.json` |
| Pooled file used as result | false | `outputs/merge_qc.json` |
| Depth threshold | 10 | `outputs/longread_vs_bisulfite_summary.md` |
| All shared CpGs n / Pearson r / Spearman rho / MAD | 27578816 / 0.977356 / 0.946576 / 0.051579 | `outputs/longread_vs_bisulfite_summary.md` |
| Clock CpGs n / Pearson r / Spearman rho / MAD | 7908 / 0.978443 / 0.932566 / 0.050021 | `outputs/longread_vs_bisulfite_summary.md` |
| Clock probes in model | 8000 | `outputs/longread_vs_bisulfite_summary.md` |
| Clock CpGs covered (long-read / bisulfite / both), depth ≥ 10 | 7931 / 7967 / 7908 | `outputs/longread_vs_bisulfite_summary.md` |
| Nonzero ElasticNet coefficients | 2314 | `outputs/longread_vs_bisulfite_summary.md` |
| SAMPLE merged bedMethyl size | 747861972 bytes | `docs/pool_bedmethyl_dryrun_compare.md` |
| Overnight byte re-merge vs SAMPLE | not comparable (historical U7); V2 lex compare identical SHA | `docs/pool_bedmethyl_dryrun_compare.md` |
| V2 lex pool rows_out / coverage mismatches | 58045404 / 0 | `docs/december_report_facts.md` |
| X5 long-read vs bisulfite re-run | exit 0; diff empty; all n=27578816 r=0.977356; clock n=7908 r=0.978443 | `docs/december_report_facts.md` |
| Recovered pool script | `scripts/clock/pool_wf_mods_bedmethyl.py` from `origin/chore/sept-followup-to-main` @ `82623fd` | `docs/december_report_facts.md` |
| Re-implementation + unit tests | `scripts/clock/pool_bedmethyl_haplotypes.py`; 3 passed; `--contig-order` lex default | `docs/december_report_facts.md` |

---

## eQTL

**Earlier REST Dec run (original checkout):** stopped — eQTL Catalogue REST API
returned HTTP 410 on four requests; no variant queries; association tables not
written [`docs/december_report_facts.md`].

**Overnight tabix December run (V5) + integrity audit (Y1):** completed;
accounting assertion PASS (`docs/eqtl_run_audit.md`).

| Item | Value | Source |
|------|-------|--------|
| Earlier REST run_status | stopped; four HTTP 410 | `docs/december_report_facts.md` |
| GTEx ge datasets from metadata (tabix smoke) | 49 | `docs/eqtl_smoke_test.md` |
| brain+blood vs locked 14 | exact match | `docs/eqtl_smoke_test.md` |
| Smoke design | 3 variants × 2 datasets; all pair_status `returned` | `docs/eqtl_smoke_test.md` |
| Smoke after within-query BH | n_significant_variants 0; n_host_genes 0; n_distinct_egenes 0 | `docs/eqtl_smoke_test.md` |
| December live panel disposition | processed 44; manual 3; failed 0; assert 44+3+0=47 | `docs/eqtl_run_summary.md`; `docs/eqtl_run_audit.md` |
| Pair outcomes | returned 610; no data 6; error 0 | `docs/eqtl_run_audit.md` |
| Three FDR counts (“12/11/29”) | n_significant_variants 12; n_host_genes 11; n_distinct_egenes 29 | `docs/eqtl_run_audit.md` |
| Y1 assertion | PASS; unaccounted [] | `docs/eqtl_run_audit.md` |
| Client on this branch | `EqtlTabixClient` in `src/rogen_aging/eqtl/client.py` | `docs/december_report_facts.md` |

---

## mtDNA

**Status:** stopped — public validation samples CSV absent; concordance null
[`outputs/mt_provenance.json`].

| Item | Value | Source |
|------|-------|--------|
| chrM asserted length | 16569 bp; pass true | `outputs/mt_provenance.json` |
| `.fai` line (session) | `chrM	16569	3132390908	70	71` | `docs/december_report_facts.md` |
| NUMT status / note | absent; NUMT filtering not applied | `outputs/mt_provenance.json` |
| Thresholds recorded | min_depth 10; min_vaf 0.05; contig_name chrM | `outputs/mt_provenance.json` |
| Public sample count available | 0; concordance not run | `docs/mtdna_validation_samples_REQUEST.md` |

---

## UK Biobank

**Status:** Stage 2 not run [`outputs/ukb_cost_estimate.md`].

| Item | Value | Source |
|------|-------|--------|
| Stage 2 / cost figure | Stage 2 not run; no cost figure | `outputs/ukb_cost_estimate.md` |
| Protocols at estimate authorship | analysis/access/cost-log described as missing | `outputs/ukb_cost_estimate.md` |
| Protocol trio location | `origin/docs/ukb-rap-protocols` @ `9833998`; not duplicated on overnight branch | `docs/overnight_stops/T4_STOP.md` |
| Policy checklist | present; AMS Git Audit Tool not in repository | `docs/UKB_POLICY_CHECKLIST.md` |
| PR #12 | merged=true; merge `ba35054207a378af6e37a0767c3cf08aeca9d025`; merged_at 2026-12-16T16:19:04Z | GitHub API via facts sheet |

---

## Extraction benchmark

**Status:** Stopped. Complete, validated gold rows cover 0 papers, which is under
20 [`outputs/benchmark_report.md`].

| Item | Value | Source |
|------|-------|--------|
| Gold table rows | 47 | `outputs/benchmark_report.md` |
| Complete validated rows | 0 | `outputs/benchmark_report.md` |
| Distinct papers | 0 | `outputs/benchmark_report.md` |
| Model calls | zero | `outputs/benchmark_report.md` |
| `scripts/benchmark_llm_extraction.py` | was not written | `outputs/benchmark_report.md` |

---

## Software engineering

| Item | Value | Source |
|------|-------|--------|
| Original checkout dirty tracked paths | none | `docs/local_edits_report.md` |
| AMS tool | not found / not run | `docs/local_edits_report.md` |
| samtools | not installed | `docs/local_edits_report.md` |
| Prior branch locations | UKB protocols, EqtlTabixClient, allele-direction worklist, mtDNA request, pool script | `docs/where_is_what.md` |
| U10 pytest | 272 passed, 5 skipped | `docs/december_report_facts.md` |
| V8 pytest | 277 passed, 5 skipped | `docs/december_report_facts.md` |
| X8 pytest | 283 passed, 4 skipped | `docs/december_report_facts.md` |
| Y9 pytest | 291 passed, 4 skipped, 3 warnings | `docs/december_report_facts.md` |
| Historical skip reasons | samtools×2; pod5 unscanned fixture×1; Zhou manifest missing×1; snps_validated.csv missing×1 | `docs/december_report_facts.md` |
| Y4 | samtools skips left; new pysam synthetic BAM tests added | `docs/skipped_tests.md` |

---

## Not done in December

From the facts sheet “Not produced” list, updated only where the overnight
worktree now holds the named artefact:

| Artefact | Status |
|----------|--------|
| `outputs/eqtl_associations.csv` | Not produced |
| `outputs/eqtl_status_per_row.csv` | Not produced |
| `outputs/haplogroup_concordance.csv` | Not produced |
| `outputs/mtcn_estimates.csv` | Not produced |
| `outputs/mt_calls/` | Not produced |
| `outputs/ukb_field_check.csv` | Not produced |
| `outputs/ukb_cost_log.csv` | Not produced on overnight HEAD (exists on `origin/docs/ukb-rap-protocols` only) |
| `docs/UKB_ANALYSIS_PROTOCOL.md` / `docs/UKB_RAP_ACCESS_PROTOCOL.md` / `docs/UKB_COST_LOG_PROTOCOL.md` | Not on overnight HEAD (present on `origin/docs/ukb-rap-protocols`) |
| `scripts/benchmark_llm_extraction.py` | Not produced |
| `data/external/mtdna_validation_samples.csv` | Not produced (validator/CLI/tests for the schema exist on this branch; no real samples file) |
| `data/external/mtdna/numt_mask.bed` | Not produced |
| `data/external/Human.MitoCarta3.0.xlsx` | Not produced |
| `data/methylation/HM450_probe_annotation.csv` | Not produced |
| `outputs/allele_direction_worklist.csv` | Not on overnight HEAD (present on `origin/feature/allele-direction-worklist`) |
| `outputs/allele_direction_validator_report.json` | Not on overnight HEAD (present on that feature branch) |
| `pyaging_data/` clock files (horvath2013, hannum) | Not verified present in the facts pass |

Now present on overnight HEAD (named in facts as branch work, not as the missing
outputs above): `EqtlTabixClient`; recovered and re-implemented bedMethyl pool
scripts; `docs/mtdna_validation_samples_REQUEST.md`; allele-direction status doc;
package gate `rogen_aging.mtdna.validation_samples` and CLI `validate_mtdna_samples`.
