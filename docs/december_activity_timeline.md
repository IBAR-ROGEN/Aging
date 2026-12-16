# December activity timeline (2026-12-01 to 2026-12-16)

Period: 2026-12-01 through 2026-12-16, Asia/Jerusalem (UTC+2).

**Caution:** a timestamp can come from a copy, a checkout, or a rebase; it is not proof of when the work was performed.

Sources:
- Git: `git log --all --since=2026-12-01 --until=2026-12-17` (author dates); branch containment via `git branch -a --contains <hash>`.
- Filesystem: original checkout `/Users/mityatoren/code/rogen_aging` under `outputs/`, `docs/`, `analysis/longevity/`, `data/dryrun/`, `scripts/`; mtime via `stat`; tracked/ignored/untracked via `git check-ignore` / `git ls-files` in that checkout.

Counts from this run: 18 commits; 134 filesystem paths with mtime in range.

Weekend / public-holiday dates in range: 2026-12-01, 2026-12-05, 2026-12-06, 2026-12-12, 2026-12-13.

## 2026-12-06 (Sun; Sun)

### Git commits

- `80121a4` | 2026-12-06 12:49:20 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Document that this repo holds no UK Biobank participant-level data.
  - files: README.md
- `34391be` | 2026-12-06 12:50:03 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Record how the synthetic UKB generators draw each column.
  - files: docs/SYNTHETIC_UKB_GENERATOR.md, docs/SYNTHETIC_UKB_RAP_GENERATOR.md
- `42f77e7` | 2026-12-06 12:51:50 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Mark committed synthetic fixtures and generator outputs.
  - files: scripts/clock/evaluate_methylation_clock.py, scripts/eda/eda_mock_integration.py, scripts/make_synthetic_methylation.py, src/rogen_aging/clock/data.py, src/rogen_aging/ukb/mock_clinical.py, src/rogen_aging/ukb/mock_rap.py, synthetic/GENERATION_PARAMS.json, synthetic/README.md, synthetic/SYNTHETIC — beta_matrix.parquet, synthetic/SYNTHETIC — clock_metrics.json, synthetic/SYNTHETIC — metadata.csv, test_data/README.md, test_data/mock_clinical_data.csv, test_data/mock_clock_wide.csv, test_data/mock_epigenetic_clinical.csv, tests/test_mock_clinical_csv.py, tests/test_ukb_mock_gen.py
- `41348b2` | 2026-12-06 13:03:19 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Fail UKB checks on participant ids, RAP paths, and blocked file types.
  - files: config/sensitive_extension_allowlist.txt, docs/UKBB_CI_COMPLIANCE_AUDIT.md, docs/UKB_COMPLIANCE_AUDITOR.md, docs/UKB_PRE_COMMIT_HOOK.md, notebooks/03_validation_and_compliance/UKB_Compliance_Auditor.ipynb, scripts/dev/security_check.sh, scripts/dev/ukbb_ci_compliance_audit.sh, src/rogen_aging/privacy/repo_policy.py, tests/test_ukb_repo_scan.py, tests/test_ukbb_ci_compliance_audit.py
- `a466111` | 2026-12-06 13:03:39 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Add a UK Biobank pre-push checklist.
  - files: docs/UKB_POLICY_CHECKLIST.md

### Filesystem (original checkout)

(none)

## 2026-12-16 (Wed)

### Git commits

- `6065ab1` | 2026-12-16 14:31:59 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Record which analysis inputs are actually on disk.
  - files: INPUT_MANIFEST.md
- `1eb9b36` | 2026-12-16 17:08:33 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Document POD5 metadata repro, intake edge-case tests, and branch status.
  - files: docs/branch_status.md, scripts/repro_metadata_error.py, tests/test_intake.py
- `9447ccb` | 2026-12-16 17:12:31 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Install uv before the strict UKB compliance audit in CI.
  - files: .github/workflows/ci.yml
- `6cef0dc` | 2026-12-16 18:01:01 +0200 | branches: docs/december-report-facts, docs/ukb-policy-alignment, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-policy-alignment, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Stream Bismark .cov reads and add long-read vs bisulfite tooling.
  - files: scripts/clock/compare_longread_vs_bisulfite.py, scripts/clock/merge_haplotype_bedmethyl.py, scripts/clock/ont_vs_bisulfite_genomewide.py, tests/test_bismark_cov_reader.py
- `ba35054` | 2026-12-16 18:19:03 +0200 | branches: docs/december-report-facts, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Merge pull request #12 from IBAR-ROGEN/docs/ukb-policy-alignment
  - files: (no file list; merge commit)
- `0004bb4` | 2026-12-16 18:20:29 +0200 | branches: docs/december-report-facts, fix/ci-omitted-tests-mypy, origin/docs/december-report-facts, origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/fix/ci-omitted-tests-mypy, origin/main, overnight/2026-12-17
  - subject: Merge origin/main into fix/ci-omitted-tests-mypy
  - files: (no file list; merge commit)
- `556bf92` | 2026-12-16 21:45:39 +0200 | branches: origin/docs/ukb-rap-protocols, origin/feature/allele-direction-worklist, origin/feature/eqtl-tabix-client, origin/feature/mtdna-validation-samples, origin/main
  - subject: Merge pull request #9 from IBAR-ROGEN/fix/ci-omitted-tests-mypy
  - files: (no file list; merge commit)
- `7f4bff0` | 2026-12-16 19:56:04 +0000 | branches: origin/feature/eqtl-tabix-client
  - subject: Add EqtlTabixClient for eQTL Catalogue FTP sumstats access.
  - files: pyproject.toml, scripts/eqtl/query_eqtl_catalogue.py, scripts/eqtl/smoke_eqtl_tabix.py, src/rogen_aging/eqtl/__init__.py, src/rogen_aging/eqtl/client.py, src/rogen_aging/eqtl/stats.py, tests/fixtures/eqtl_tabix/build_fixture.py, tests/test_eqtl_tabix_client.py, tests/test_query_eqtl_catalogue.py, uv.lock
- `7d9d77d` | 2026-12-16 21:31:41 +0000 | branches: origin/feature/mtdna-validation-samples
  - subject: Document missing public mtDNA haplogroup validation samples.
  - files: .gitignore, outputs/mtdna_validation_samples_REQUEST.md
- `9833998` | 2026-12-16 21:32:00 +0000 | branches: origin/docs/ukb-rap-protocols
  - subject: Add UKB RAP analysis, access, and cost-log protocols.
  - files: .gitignore, docs/UKB_ANALYSIS_PROTOCOL.md, docs/UKB_COST_LOG_PROTOCOL.md, docs/UKB_RAP_ACCESS_PROTOCOL.md, outputs/ukb_cost_log.csv
- `5c00471` | 2026-12-16 21:32:39 +0000 | branches: origin/feature/allele-direction-worklist
  - subject: Add allele-direction curation worklist without inferring effects.
  - files: .gitignore, outputs/allele_direction_status.json, outputs/allele_direction_validator_report.json, outputs/allele_direction_worklist.csv, scripts/curation/build_allele_direction_worklist.py
- `f329275` | 2026-12-16 21:32:49 +0000 | branches: origin/feature/allele-direction-worklist
  - subject: Refresh allele-direction status after worklist commit.
  - files: outputs/allele_direction_status.json
- `a90cae9` | 2026-12-16 23:56:50 +0200 | branches: docs/december-report-facts, origin/docs/december-report-facts, overnight/2026-12-17
  - subject: Add December inventory report facts and PR #12 local drafts.
  - files: docs/december_report_facts.md, docs/local_edits_report.md, docs/pr12_description_draft.md

### Filesystem (original checkout)

- `analysis/longevity/.gitkeep` | mtime 2026-12-16T18:20:25.795918+02:00 | size 0 bytes | tracked
- `analysis/longevity/integrated_evidence.csv` | mtime 2026-12-16T18:20:25.796246+02:00 | size 14847 bytes | tracked
- `analysis/longevity/integrated_evidence_2026-12-16.csv` | mtime 2026-12-16T14:36:32.699837+02:00 | size 14847 bytes | ignored
- `analysis/longevity/integrated_evidence_dot_matrix.png` | mtime 2026-12-16T18:20:25.797722+02:00 | size 224749 bytes | tracked
- `analysis/longevity/integrated_evidence_provenance.json` | mtime 2026-12-16T18:20:25.798172+02:00 | size 7792 bytes | tracked
- `analysis/longevity/longevity_gwas_lookup.csv` | mtime 2026-12-16T18:20:25.798633+02:00 | size 37869 bytes | tracked
- `analysis/longevity/longevity_gwas_lookup_forest.png` | mtime 2026-12-16T18:20:25.799623+02:00 | size 50806 bytes | tracked
- `analysis/longevity/longevity_gwas_lookup_provenance.json` | mtime 2026-12-16T18:20:25.800117+02:00 | size 10949 bytes | tracked
- `analysis/longevity/release_checks/integrated_evidence.json` | mtime 2026-12-16T18:20:25.800636+02:00 | size 769 bytes | tracked
- `analysis/longevity/release_checks/longevity_gwas_lookup.json` | mtime 2026-12-16T18:20:25.800891+02:00 | size 771 bytes | tracked
- `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz` | mtime 2026-12-16T16:04:30.938571+02:00 | size 747861972 bytes | ignored
- `docs/ACTIVITIES.md` | mtime 2026-12-16T18:20:25.811713+02:00 | size 16631 bytes | tracked
- `docs/CLOCK_ARTIFACT_AUDIT.md` | mtime 2026-12-16T18:20:25.812133+02:00 | size 5258 bytes | tracked
- `docs/CLOCK_BENCHMARK.md` | mtime 2026-12-16T18:20:25.812420+02:00 | size 6616 bytes | tracked
- `docs/CLOCK_LIBRARY.md` | mtime 2026-12-16T18:20:28.274715+02:00 | size 4825 bytes | tracked
- `docs/CLOCK_SEX_CHECK.md` | mtime 2026-12-16T18:20:25.812816+02:00 | size 1673 bytes | tracked
- `docs/CLOCK_TRANSFER_CHECK.md` | mtime 2026-12-16T18:20:25.813092+02:00 | size 3174 bytes | tracked
- `docs/CODE_MODULES_REFERENCE.md` | mtime 2026-12-16T18:20:25.813448+02:00 | size 7328 bytes | tracked
- `docs/CONTRIBUTING.md` | mtime 2026-12-16T18:20:25.813789+02:00 | size 3689 bytes | tracked
- `docs/DATA_FLOW.md` | mtime 2026-12-16T18:20:25.814202+02:00 | size 4625 bytes | tracked
- `docs/EQTL_TABLES_PROVENANCE.md` | mtime 2026-12-16T18:20:25.814467+02:00 | size 3876 bytes | tracked
- `docs/GENOMICS_ANALYSIS.md` | mtime 2026-12-16T18:20:25.814811+02:00 | size 7810 bytes | tracked
- `docs/GSE40279_CLOCK_TRAINING.md` | mtime 2026-12-16T18:20:25.815316+02:00 | size 10025 bytes | tracked
- `docs/HG002_DRYRUN.md` | mtime 2026-12-16T18:20:25.815559+02:00 | size 1957 bytes | tracked
- `docs/INTEGRATIVE_PIPELINE.md` | mtime 2026-12-16T18:20:25.816001+02:00 | size 9632 bytes | tracked
- `docs/JULY_ANNOTATION_PIPELINE.md` | mtime 2026-12-16T18:20:25.816332+02:00 | size 3495 bytes | tracked
- `docs/LONGEVITY_GWAS_LOOKUP.md` | mtime 2026-12-16T18:20:25.816694+02:00 | size 6307 bytes | tracked
- `docs/METHYLATION_CLOCK_VALIDATION.md` | mtime 2026-12-16T18:20:25.817066+02:00 | size 7796 bytes | tracked
- `docs/PENDING_ALLELES.md` | mtime 2026-12-16T18:20:25.817359+02:00 | size 5354 bytes | tracked
- `docs/PROJECT_STRUCTURE.md` | mtime 2026-12-16T18:20:25.817716+02:00 | size 9807 bytes | tracked
- `docs/RO_LONGEVITY_PANEL.md` | mtime 2026-12-16T18:20:25.817927+02:00 | size 7976 bytes | tracked
- `docs/SYNTHETIC_UKB_GENERATOR.md` | mtime 2026-12-16T18:20:25.818306+02:00 | size 5225 bytes | tracked
- `docs/SYNTHETIC_UKB_RAP_GENERATOR.md` | mtime 2026-12-16T18:20:25.818629+02:00 | size 8161 bytes | tracked
- `docs/TOOLCHAIN_SEPT2026.md` | mtime 2026-12-16T18:20:25.818988+02:00 | size 2942 bytes | tracked
- `docs/UKBB_CI_COMPLIANCE_AUDIT.md` | mtime 2026-12-16T18:20:25.819494+02:00 | size 8519 bytes | tracked
- `docs/UKB_COMPLIANCE_AUDITOR.md` | mtime 2026-12-16T18:20:25.819826+02:00 | size 4561 bytes | tracked
- `docs/UKB_POLICY_CHECKLIST.md` | mtime 2026-12-16T18:20:25.820099+02:00 | size 1573 bytes | tracked
- `docs/UKB_PRE_COMMIT_HOOK.md` | mtime 2026-12-16T18:20:25.820325+02:00 | size 5423 bytes | tracked
- `docs/WORKFLOWS.md` | mtime 2026-12-16T18:20:25.820689+02:00 | size 12219 bytes | tracked
- `docs/branch_status.md` | mtime 2026-12-16T18:20:25.821042+02:00 | size 12310 bytes | tracked
- `docs/december_report_facts.md` | mtime 2026-12-16T23:37:26.502408+02:00 | size 13331 bytes | tracked
- `docs/gwas/README_deelen2019_GCST008598.txt` | mtime 2026-12-16T18:20:25.821440+02:00 | size 889 bytes | tracked
- `docs/gwas/README_deelen2019_GCST008599.txt` | mtime 2026-12-16T18:20:25.821669+02:00 | size 889 bytes | tracked
- `docs/gwas/README_timmers2019_datashare.txt` | mtime 2026-12-16T18:20:25.822089+02:00 | size 1476 bytes | tracked
- `docs/local_edits_report.md` | mtime 2026-12-16T23:32:22.069953+02:00 | size 4617 bytes | tracked
- `docs/mtdna/README.md` | mtime 2026-12-16T18:20:25.822420+02:00 | size 4146 bytes | tracked
- `docs/notes/august_branches_status.md` | mtime 2026-12-16T18:20:25.822748+02:00 | size 4555 bytes | tracked
- `docs/notes/pod5_run_info.md` | mtime 2026-12-16T18:20:25.823054+02:00 | size 2835 bytes | tracked
- `docs/pr12_description_draft.md` | mtime 2026-12-16T23:32:25.499872+02:00 | size 3250 bytes | tracked
- `docs/reports/2026-09-27_technical_report.md` | mtime 2026-12-16T18:20:25.823508+02:00 | size 28208 bytes | tracked
- `docs/reports/2026-10-30_technical_report.md` | mtime 2026-12-16T18:20:25.823884+02:00 | size 25523 bytes | tracked
- `outputs/Fig_Clock_MAE_by_decade.png` | mtime 2026-12-16T18:20:25.829512+02:00 | size 36887 bytes | tracked
- `outputs/Fig_Clock_Predicted_vs_Chronological.png` | mtime 2026-12-16T18:20:25.831045+02:00 | size 196148 bytes | tracked
- `outputs/Fig_Clock_Residuals.png` | mtime 2026-12-16T18:20:25.832532+02:00 | size 159093 bytes | tracked
- `outputs/ams_git_audit_tool_search.txt` | mtime 2026-12-16T23:31:24.480418+02:00 | size 988 bytes | ignored
- `outputs/archive/fixture_2026-07/Figure_Epigenetic_Clock_Panels.pdf` | mtime 2026-12-16T18:20:25.833093+02:00 | size 28014 bytes | tracked
- `outputs/archive/fixture_2026-07/Figure_Epigenetic_Clock_Panels.png` | mtime 2026-12-16T18:20:25.834941+02:00 | size 318448 bytes | tracked
- `outputs/archive/fixture_2026-07/Figure_Epigenetic_Clock_Panels.svg` | mtime 2026-12-16T18:20:25.836301+02:00 | size 94697 bytes | tracked
- `outputs/archive/fixture_2026-07/README.md` | mtime 2026-12-16T18:20:25.836891+02:00 | size 139 bytes | tracked
- `outputs/archive/fixture_2026-07/clock_metrics.json` | mtime 2026-12-16T18:20:25.837358+02:00 | size 695 bytes | tracked
- `outputs/benchmark_report.md` | mtime 2026-12-16T16:15:06.271917+02:00 | size 1677 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_1.body` | mtime 2026-12-16T14:58:20.055174+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_1.json` | mtime 2026-12-16T14:58:20.060813+02:00 | size 354 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_2.body` | mtime 2026-12-16T14:58:22.674685+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_2.json` | mtime 2026-12-16T14:58:22.681978+02:00 | size 354 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_3.body` | mtime 2026-12-16T14:58:27.344803+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_3.json` | mtime 2026-12-16T14:58:27.356278+02:00 | size 354 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_4.body` | mtime 2026-12-16T14:58:35.823733+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_20261216T125819Z_attempt_4.json` | mtime 2026-12-16T14:58:35.828360+02:00 | size 354 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_1.body` | mtime 2026-12-16T14:46:34.121225+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_1.json` | mtime 2026-12-16T14:46:34.128503+02:00 | size 499 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_2.body` | mtime 2026-12-16T14:46:36.727525+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_2.json` | mtime 2026-12-16T14:46:36.740847+02:00 | size 499 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_3.body` | mtime 2026-12-16T14:46:41.542325+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_3.json` | mtime 2026-12-16T14:46:41.548028+02:00 | size 499 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_4.body` | mtime 2026-12-16T14:46:49.990527+02:00 | size 112 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_4.json` | mtime 2026-12-16T14:46:49.999110+02:00 | size 499 bytes | ignored
- `outputs/cache_eqtl/datasets_gtex_ge_attempt_5.json` | mtime 2026-12-16T14:45:54.930657+02:00 | size 384 bytes | ignored
- `outputs/december_activity_timeline.csv` | mtime 2026-12-16T18:01:38.834279+02:00 | size 7523 bytes | ignored
- `outputs/december_activity_timeline.md` | mtime 2026-12-16T18:01:38.834481+02:00 | size 11103 bytes | ignored
- `outputs/eqtl_run_manifest.json` | mtime 2026-12-16T14:58:42.283167+02:00 | size 1300 bytes | ignored
- `outputs/label_diff.csv` | mtime 2026-12-16T14:36:32.700964+02:00 | size 5129 bytes | ignored
- `outputs/longread_vs_bisulfite_summary.md` | mtime 2026-12-16T16:10:36.420179+02:00 | size 3287 bytes | ignored
- `outputs/merge_qc.json` | mtime 2026-12-16T16:07:16.016659+02:00 | size 6451 bytes | ignored
- `outputs/mt_provenance.json` | mtime 2026-12-16T15:35:21.923376+02:00 | size 6733 bytes | ignored
- `outputs/needs_manual_resolution.csv` | mtime 2026-12-16T14:36:32.698511+02:00 | size 5883 bytes | ignored
- `outputs/provenance.json` | mtime 2026-12-16T14:36:32.703535+02:00 | size 2227 bytes | ignored
- `outputs/pytest_q_rs.txt` | mtime 2026-12-16T23:32:02.663234+02:00 | size 1798 bytes | ignored
- `outputs/run_counts.json` | mtime 2026-12-16T14:36:32.702000+02:00 | size 374 bytes | ignored
- `outputs/ukb_cost_estimate.md` | mtime 2026-12-16T16:10:16.070530+02:00 | size 2128 bytes | ignored
- `outputs/validation_metrics.json` | mtime 2026-12-16T18:20:25.838520+02:00 | size 1067 bytes | tracked
- `scripts/__pycache__/audit_clock_artifacts.cpython-312.pyc` | mtime 2026-12-16T23:31:25.381546+02:00 | size 37746 bytes | ignored
- `scripts/__pycache__/build_eqtl_coverage.cpython-312.pyc` | mtime 2026-12-16T23:31:25.808653+02:00 | size 29916 bytes | ignored
- `scripts/audit_clock_artifacts.py` | mtime 2026-12-16T18:20:25.839577+02:00 | size 27394 bytes | tracked
- `scripts/build_eqtl_coverage.py` | mtime 2026-12-16T18:20:25.840080+02:00 | size 21876 bytes | tracked
- `scripts/clock/__pycache__/evaluate_methylation_clock.cpython-312.pyc` | mtime 2026-12-16T23:31:25.814507+02:00 | size 43430 bytes | ignored
- `scripts/clock/__pycache__/ont_clock_site_coverage.cpython-312.pyc` | mtime 2026-12-16T23:31:25.868107+02:00 | size 19671 bytes | ignored
- `scripts/clock/__pycache__/ont_vs_bisulfite_genomewide.cpython-312.pyc` | mtime 2026-12-16T23:31:26.550364+02:00 | size 34197 bytes | ignored
- `scripts/clock/benchmark_published_clocks.py` | mtime 2026-12-16T18:20:25.840581+02:00 | size 17591 bytes | tracked
- `scripts/clock/clock_sex_check.py` | mtime 2026-12-16T18:20:25.840913+02:00 | size 12879 bytes | tracked
- `scripts/clock/compare_longread_vs_bisulfite.py` | mtime 2026-12-16T18:20:25.841331+02:00 | size 28659 bytes | tracked
- `scripts/clock/evaluate_methylation_clock.py` | mtime 2026-12-16T18:20:25.841815+02:00 | size 36229 bytes | tracked
- `scripts/clock/merge_haplotype_bedmethyl.py` | mtime 2026-12-16T18:20:25.842185+02:00 | size 22569 bytes | tracked
- `scripts/clock/ont_clock_site_coverage.py` | mtime 2026-12-16T18:20:25.842517+02:00 | size 15009 bytes | tracked
- `scripts/clock/ont_vs_bisulfite_genomewide.py` | mtime 2026-12-16T18:20:25.842847+02:00 | size 26400 bytes | tracked
- `scripts/curation/make_curation_worksheet.py` | mtime 2026-12-16T18:20:25.843266+02:00 | size 8848 bytes | tracked
- `scripts/curation/validate_longevity_allele_direction.py` | mtime 2026-12-16T18:20:25.843561+02:00 | size 13160 bytes | tracked
- `scripts/dev/security_check.sh` | mtime 2026-12-16T18:20:25.843818+02:00 | size 4718 bytes | tracked
- `scripts/dev/ukbb_ci_compliance_audit.sh` | mtime 2026-12-16T18:20:25.844161+02:00 | size 12535 bytes | tracked
- `scripts/dryrun/__pycache__/hg002_shortread_dryrun.cpython-312.pyc` | mtime 2026-12-16T23:31:25.842818+02:00 | size 68521 bytes | ignored
- `scripts/dryrun/hg002_shortread_dryrun.py` | mtime 2026-12-16T18:20:25.844624+02:00 | size 47617 bytes | tracked
- `scripts/eda/eda_mock_integration.py` | mtime 2026-12-16T18:20:25.845242+02:00 | size 2764 bytes | tracked
- `scripts/eqtl/__pycache__/map_qts_to_qtd.cpython-312.pyc` | mtime 2026-12-16T23:31:32.232862+02:00 | size 25480 bytes | ignored
- `scripts/eqtl/__pycache__/query_eqtl_catalogue.cpython-312.pyc` | mtime 2026-12-16T23:31:35.293820+02:00 | size 35383 bytes | ignored
- `scripts/eqtl/map_qts_to_qtd.py` | mtime 2026-12-16T18:20:25.845636+02:00 | size 17363 bytes | tracked
- `scripts/eqtl/query_eqtl_catalogue.py` | mtime 2026-12-16T18:20:25.846045+02:00 | size 27328 bytes | tracked
- `scripts/eqtl/verify_local_eqtl_tables.py` | mtime 2026-12-16T18:20:25.846423+02:00 | size 17530 bytes | tracked
- `scripts/figures/generate_clock_validation.py` | mtime 2026-12-16T18:20:25.846882+02:00 | size 543 bytes | tracked
- `scripts/longevity/__pycache__/integrated_evidence.cpython-312.pyc` | mtime 2026-12-16T23:31:30.952372+02:00 | size 39654 bytes | ignored
- `scripts/longevity/__pycache__/longevity_gwas_lookup.cpython-312.pyc` | mtime 2026-12-16T23:31:32.101045+02:00 | size 43063 bytes | ignored
- `scripts/longevity/integrated_evidence.py` | mtime 2026-12-16T18:20:25.847207+02:00 | size 32923 bytes | tracked
- `scripts/longevity/longevity_gwas_lookup.py` | mtime 2026-12-16T18:20:25.847621+02:00 | size 35543 bytes | tracked
- `scripts/make_synthetic_methylation.py` | mtime 2026-12-16T18:20:25.847916+02:00 | size 29036 bytes | tracked
- `scripts/mito/mitocarta_panel_overlap.py` | mtime 2026-12-16T18:20:25.848316+02:00 | size 13896 bytes | tracked
- `scripts/mtdna/__pycache__/estimate_mtdna_copy_number.cpython-312.pyc` | mtime 2026-12-16T23:31:26.016171+02:00 | size 18175 bytes | ignored
- `scripts/mtdna/__pycache__/extract_and_call_mtdna.cpython-312.pyc` | mtime 2026-12-16T15:34:22.582579+02:00 | size 37217 bytes | ignored
- `scripts/mtdna/estimate_mtdna_copy_number.py` | mtime 2026-12-16T18:20:25.848780+02:00 | size 12212 bytes | tracked
- `scripts/mtdna/extract_and_call_mtdna.py` | mtime 2026-12-16T18:20:25.849214+02:00 | size 29276 bytes | tracked
- `scripts/panel/__pycache__/ro_longevity_panel_power.cpython-312.pyc` | mtime 2026-12-16T23:31:26.129562+02:00 | size 74207 bytes | ignored
- `scripts/panel/__pycache__/ro_longevity_panel_sanity.cpython-312.pyc` | mtime 2026-12-16T23:31:26.131310+02:00 | size 6932 bytes | ignored
- `scripts/panel/ro_longevity_panel_power.py` | mtime 2026-12-16T18:20:25.849857+02:00 | size 64840 bytes | tracked
- `scripts/panel/ro_longevity_panel_sanity.py` | mtime 2026-12-16T18:20:25.850197+02:00 | size 5659 bytes | tracked
- `scripts/reports/build_results_table.py` | mtime 2026-12-16T18:20:25.850627+02:00 | size 24003 bytes | tracked
- `scripts/repro_metadata_error.py` | mtime 2026-12-16T18:20:25.851126+02:00 | size 5282 bytes | tracked

## Weekend / public-holiday dates with no recorded items

- 2026-12-01 (public holiday; Tue): no commits and no filesystem mtimes in range under the scanned directories.
- 2026-12-05 (Sat; Sat): no commits and no filesystem mtimes in range under the scanned directories.
- 2026-12-12 (Sat; Sat): no commits and no filesystem mtimes in range under the scanned directories.
- 2026-12-13 (Sun; Sun): no commits and no filesystem mtimes in range under the scanned directories.

