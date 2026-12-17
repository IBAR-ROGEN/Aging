# Overnight run report — 2026-12-17

Branch: `overnight/2026-12-17`
Worktree: `/Users/mityatoren/code/rogen-overnight`
Original checkout: `/Users/mityatoren/code/rogen_aging` (left untouched after worktree create)
Base HEAD at start: `a90cae9`

## Rules checkpoint

- R1: `git status --short` in original checkout before worktree: empty. Worktree created with `git worktree add -b overnight/2026-12-17 ../rogen-overnight HEAD`.
- Isolation: all commits below are in the worktree only.

## Task table

| Task | Status | Produced | Blockers | Commands / real numbers |
|------|--------|----------|----------|-------------------------|
| T1 | DONE | `docs/december_activity_timeline.md`, `docs/december_activity_timeline.csv` | none | `git log --all --since=2026-12-01 --until=2026-12-17`; filesystem mtime scan of original checkout under outputs/, docs/, analysis/longevity/, data/dryrun/, scripts/. Counts: 18 commits; 134 filesystem paths; 152 CSV rows; days with content 2026-12-06 and 2026-12-16. |
| T2 | DONE | `docs/local_edits_report.md`, `docs/pr12_description_draft.md`, `docs/ams_git_audit_tool_search.txt` | Original checkout has no unstaged/untracked clock/bisulfite edits (already clean). AMS tool not in repo (not run). | Original `git status --short` empty. `uv run pytest -q -rs` in worktree: 247 passed, 5 skipped, 0 failed (34.44s); collect-only 252. samtools: not installed. PR #12 live: merged=`true`, merge `ba35054`, closed. |
| T4 | STOPPED | `docs/overnight_stops/T4_STOP.md` | UKB protocol trio already on `origin/docs/ukb-rap-protocols` @ `9833998`; cost-log template columns NOT IN CHECKLIST so template not invented | Read checklist + original `outputs/ukb_cost_estimate.md`. No Stage 1/2. |
| T5 | DONE | `src/rogen_aging/eqtl/` (`EqtlTabixClient`), `tests/test_eqtl_tabix_client.py`, `tests/fixtures/eqtl_tabix/build_fixture.py`, `scripts/eqtl/smoke_eqtl_tabix.py`, `docs/eqtl_smoke_test.md`; query script wired to client; `pysam` in main deps | Prior work also on `origin/feature/eqtl-tabix-client` @ `7f4bff0` (not cherry-picked as a commit; re-landed). CLI tabix absent; pysam used. | Unit: 15 passed (`test_eqtl_tabix_client` + `test_query_eqtl_catalogue`). Smoke 3×2: GTEx ge n=49; brain+blood == locked 14; header printed; pair_status all returned; counts after BH: n_significant_variants=0, n_host_genes=0, n_distinct_egenes=0. |
| T6 | PARTIAL | `docs/allele_direction_status.md`, `docs/overnight_stops/T6_STOP.md`; local gitignored `outputs/allele_direction_status.json` | Worklist/builder already on `origin/feature/allele-direction-worklist` (not duplicated). Curation alleles/PMIDs still empty. | Curation rows=47, filled allele=0, filled pmid=0. Other-branch worklist rows=74, ready_for_validator=0. PubMed esummary: 4/4 PMIDs pmid_check. |
| T7 | STOPPED | `docs/mtdna_validation_samples_REQUEST.md` | No ≥10 public haplogroup sample table; NUMT mask and MitoCarta xlsx absent. Concordance not run. | chrM length from original `.fai`: 16569 (line `chrM\t16569\t…`). Original `outputs/mt_provenance.json`: asserted_bp=16569, pass=true, concordance=null. Other-branch request note at `origin/feature/mtdna-validation-samples` @ `7d9d77d` (outputs/). |
| T8 | DONE | `scripts/clock/pool_wf_mods_bedmethyl.py` (recovered), `scripts/clock/pool_bedmethyl_haplotypes.py` (re-implementation), `tests/test_pool_bedmethyl_haplotypes.py`, `docs/pool_bedmethyl_dryrun_compare.md` | Full SAMPLE byte re-merge not run (748MB). | `uv run pytest -q tests/test_pool_bedmethyl_haplotypes.py` → 3 passed. SAMPLE size 747861972; prior merge_qc coverage_mismatch_count=0, chromosome_order_matches_fai=true; overnight compare status: not comparable (no byte re-hash). |
| T9 | DONE | `docs/december_report_facts.md` (rewritten) | none for facts authorship | `uv run pytest -q` at 2026-12-17 00:08:53 IST: 261 passed, 5 skipped, 3 warnings; collect-only 266. |
| T3 | DONE | `docs/where_is_what.md` | none | `git branch -a`; `git worktree list` (3 worktrees); `git stash list` (empty); path history search. UKB protocols on `origin/docs/ukb-rap-protocols` @ `9833998`; EqtlTabixClient on `origin/feature/eqtl-tabix-client` @ `7f4bff0`; allele-direction worklist on `origin/feature/allele-direction-worklist` @ `5c00471`/`f329275`; mtDNA request on `origin/feature/mtdna-validation-samples` @ `7d9d77d`; `pool_wf_mods_bedmethyl.py` on `origin/chore/sept-followup-to-main` @ `82623fd`; template CSV / `benchmark_llm_extraction.py` / `pool_bedmethyl_haplotypes.py` / `docs/allele_direction_status.md` / `docs/mtdna_validation_samples_REQUEST.md` not found. |

## U1–U10 follow-up

| Task | Status | Produced | Blockers | Commands / real numbers |
|------|--------|----------|----------|-------------------------|
| U1 | DONE | this report row | none | `git fetch origin` ok. `gh auth status`: logged in as mitya-toren. `gh run list --branch overnight/2026-12-17`: **0 runs** (API total_count=0). Cause: `.github/workflows/ci.yml` triggers only `push` to `[main, master]` and `pull_request`; branch push alone does not start CI. Per R1 no PR opened. Latest unrelated main CI: run 49888378474 success https://github.com/IBAR-ROGEN/Aging/actions/runs/49888378474. No job failures from this branch to fix. pysam: not exercised on CI for this branch. |
| U2 | DONE | `docs/branch_divergence.md` | none | `git rev-list --left-right --count`: main 1/16; eqtl-tabix 2/16; allele-dir 3/16; mtdna 2/16; ukb-rap 2/16; sept-followup 1/28. `git log --oneline origin/main..HEAD | wc -l` = **16** (corrects earlier F3/F5 12/15). Conflicts via merge-tree: eqtl-tabix 5 files; ukb-rap `.gitignore`; sept-followup `pool_wf_mods_bedmethyl.py`; others clean. Throwaway worktree deleted. |
| U3 | DONE | `docs/eqtl_client_comparison.md`, `docs/pool_bedmethyl_comparison.md` | none | eQTL: this vs `7f4bff0` — same API, 5 allele statuses, 2.0s limit, retries=4, disk cache, header-before-parse, assembly check, BH within-query, three counts; material diff=certifi SSL. Tests: this 15 passed; other throwaway 15 passed. Pool: recovered lex order vs re-impl `.fai` order; 3 pool tests passed. R13: neither deleted. |
| U4 | DONE | report row only (no code change) | none | `uv run python scripts/repro_metadata_error.py` exit **2**: documented silent `pod5 metadata not scanned` failure **not reproduced**. Underlying `AttributeError: Reader has no attribute run_infos` still present on pod5 0.3.49; current `_scan_pod5` uses `run_info_table` and raises IntakeError on leak. Fix commit via `git log -S run_info_table -- src/rogen_aging/intake/leakcheck.py`: `7da4490` (2026-11-24 Asia/Jerusalem +0200). No secure-intake acceptance change. |
| U5 | DONE | `docs/test_command_consistency.md`; report pysam/skips; fix `docs/pr12_description_draft.md` skip-baseline wording | none | (a) `pytest -q -rs` HEAD: **261 passed, 5 skipped**. Same 5 skips at `a90cae9` (**247 passed, 5 skipped**): samtools×2; pod5-unscanned fixture; Zhou manifest missing; snps_validated.csv missing. **0 new skips** vs a90cae9 (task’s “baseline of 3” not observed at a90cae9). (b) pysam: pyproject main `>=0.24.1`, optional seq `>=0.22`; lock **0.24.1**. CI: `ubuntu-latest`, `uv sync --frozen --extra dev`, requires-python>=3.12. Lock wheels include `cp312-manylinux_2_24_x86_64.manylinux_2_28_x86_64` (CI-relevant) plus macos/aarch64/musl and cp313–315. (c) consistency doc written; fixed branch-created pr12 draft only. |
| U6 | DONE | `docs/pipeline_smoke_local.md` | none | write_pipeline_fixtures exit 0; july `--demo` exit 0 (8 variants); integrative regen exit 0; all 3 result parquets present. No generated data committed. |
| U7 | PARTIAL | `docs/pool_bedmethyl_dryrun_compare.md` (updated); `docs/overnight_stops/U7_STOP.md` | byte compare blocked: re-impl requires fai-ordered inputs; dry-run hap files are lex-ordered | Disk ~17GiB free (≥3×748MiB). Ran `pool_bedmethyl_haplotypes.py` on 1/2/ungrouped READ-ONLY; exit 1 exact error `RuntimeError: not sorted in …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz: (1, 10384, 'h') after (18, 58607114, 'm')` at chr19→chr2. Temp under `/tmp` deleted. No SHA/row diff. Prior QC: chromosome_order_matches_fai=true; coverage_mismatch_count=0. Status corrected from DONE→PARTIAL (V1). |
| U8 | DONE | `src/rogen_aging/mtdna/`, CLI `validate_mtdna_samples`, `tests/test_mtdna_validation_samples.py`, REQUEST "How I will check" | none | Gate rejects missing cols/empty/dup ids/bad access/controlled/<10 public. Concordance `load_samples`→`require_for_concordance`. `uv run pytest -q tests/test_mtdna_validation_samples.py` → **11 passed**. No real `data/external/mtdna_validation_samples.csv` created. |
| U9 | DONE | `docs/december_technical_report_DRAFT.md` | none | Draft from `docs/december_report_facts.md` only; DRAFT banner; seven sections; numbers with sources; Not done updated (samples CSV still absent; validator exists). |
| U10 | DONE | finalized this report; push of `overnight/2026-12-17` | none | ruff: all passed; mypy: 76 files ok; compliance: no blocking violations; `uv run pytest -q -rs`: **272 passed, 5 skipped, 3 warnings** (31.01s). Hygiene vs `origin/main`: 25 commits ahead at tip; 39 files in diff at U10 check; no data/outputs/analysis paths; no file >1MB in diff. |

## Questions for me (resolved by user for V1–V8)

- Contig order: lexicographic stays default for SAMPLE / recovered script; inputs are **not** re-sorted. `.fai` order is opt-in via `--contig-order fai` and must fail loudly if unsorted.
- mtDNA schema: U8 columns stay (`sample_id`, `expected_haplogroup`, `haplogroup_source`, `alignment_accession`, `access`). Older names map on the extract side, not the validator.
- Do not choose which eQTL client or pool script to keep (R13).

## V1–V8 follow-up

| Task | Status | Produced | Blockers | Commands / real numbers |
|------|--------|----------|----------|-------------------------|
| V1 | DONE | `docs/overnight_stops/U7_STOP.md`; U7 honesty in this report + `docs/pool_bedmethyl_dryrun_compare.md` | none | U7 corrected DONE→PARTIAL; STOP quotes exact fai-order `RuntimeError: not sorted … (1, 10384, 'h') after (18, 58607114, 'm')`. |
| V2 | DONE | `--contig-order` on `pool_bedmethyl_haplotypes.py`; tests; updated `docs/pool_bedmethyl_dryrun_compare.md` | none | Default lexicographic. Fixture tests pass (lex == recovered bytes; fai on lex fails loudly; mismatch 0). Dry-run both scripts: rows_out **58045404**; decompressed SHA-256 **identical** `ca3d1e2c…4646` (4703411446 bytes); coverage_mismatch_count **0**. Temps deleted. |
| V3 | DONE | `docs/mtdna_column_mapping.md`; extract-side `map_legacy_sample_columns`; README aligned to U8; test | none | One documented U8 list. Older names map on extract only. `tests/test_mtdna_validation_samples.py` → mapping + gate. |
| V4 | DONE | `docs/ci_branch_trigger_proposal.md` | gh not authenticated; no `workflow_dispatch` / branch push trigger | Did **not** edit workflow. Smallest diff + `gh workflow run ci.yml --ref overnight/2026-12-17`. Runner `ubuntu-latest`; Python `>=3.12`; pysam lock **0.24.1** with `cp312-manylinux_2_24_x86_64.manylinux_2_28_x86_64` wheel. |
| V5 | DONE | `scripts/eqtl/run_december_eqtl.py`; `docs/eqtl_run_summary.md`; gitignored `outputs/eqtl_*` | none | Panel 47; brain+blood GTEx-ge **14**; manual **3** (A/T or C/G); processed **44**; failed **0**; assert 44+3+0=47. Pairs: returned 610, no data 6, error 0. Counts (within-query BH): n_significant_variants=**12**, n_host_genes=**11**, n_distinct_egenes=**29**. Outputs not committed. |
| V6 | DONE | `docs/skipped_tests.md` | none | HEAD **275→277** passed / **5** skipped; `a90cae9` **247** passed / **5** skipped; same five reasons. Consistency doc re-checked; no further branch-doc edits. |
| V7 | DONE | `scripts/dev/check_report_numbers.py`; `tests/test_check_report_numbers.py` | none | Draft numbers checked=118; unmatched=**0**. Synthetic mismatch test passes. |
| V8 | DONE | this report finalized; push | none | ruff/mypy/compliance green; `uv run pytest -q -rs`: **277 passed, 5 skipped, 3 warnings**. Hygiene: `git rev-list --count origin/main..HEAD` (print after push). No PR. |

## Finish (F1–F5)

### F1 CI-equivalent (local, this worktree)

Commands from `.github/workflows/ci.yml` that were run locally:

| Check | Result |
|-------|--------|
| `uv run ruff check src scripts tests` | All checks passed (after ruff fix on recovered `pool_wf_mods_bedmethyl.py`) |
| `uv run mypy src/rogen_aging` | Success: no issues found in 73 source files |
| `./scripts/dev/ukbb_ci_compliance_audit.sh` | No blocking violations |
| CI matrix pytest paths (integrative+ukb+clock+core) | `121 passed, 1 skipped, 3 warnings in 17.87s` |
| Full `uv run pytest -q` (T9) | `261 passed, 5 skipped, 3 warnings in 24.64s` |
| U10 re-run `uv run pytest -q -rs` | `272 passed, 5 skipped, 3 warnings in 31.01s` |
| U10 `uv run ruff check src scripts tests` | All checks passed |
| U10 `uv run mypy src/rogen_aging` | Success: no issues found in 76 source files |
| U10 `./scripts/dev/ukbb_ci_compliance_audit.sh` | No blocking violations |
| V8 `uv run ruff check src scripts tests` | All checks passed |
| V8 `uv run mypy src/rogen_aging` | Success: no issues found in 76 source files |
| V8 `./scripts/dev/ukbb_ci_compliance_audit.sh` | No blocking violations |
| V8 `uv run pytest -q -rs` | `277 passed, 5 skipped, 3 warnings in 25.58s` |

U6 locally ran fixture write + july `--demo` + integrative regen (no Actions upload/download). See `docs/pipeline_smoke_local.md`.

### F3 Diff hygiene vs `origin/main` (recorded)

- `git rev-list --count origin/main..HEAD` before V8 push commit: **34** (pre-final report commit)
- `git diff --stat origin/main..HEAD` (pre-final): 48 files changed, 5075 insertions(+), 135 deletions(-)
- No paths under `data/`, `outputs/`, or `analysis/` in the diff name list
- No file in the diff over 1 MB


### Morning commands

```bash
cd /Users/mityatoren/code/rogen-overnight
git fetch origin
git log --oneline origin/main..overnight/2026-12-17
git rev-list --count origin/main..HEAD
uv sync --extra dev --extra seq
uv run pytest -q -rs
uv run ruff check src scripts tests
uv run mypy src/rogen_aging
./scripts/dev/ukbb_ci_compliance_audit.sh
uv run validate_mtdna_samples --help
uv run python scripts/dev/check_report_numbers.py
uv run python scripts/eqtl/run_december_eqtl.py   # resumes from cache; writes gitignored outputs/
```

### Questions for me

Resolved for V1–V8 (contig-order default; U8 mtDNA schema; keep duplicate clients/scripts). No new blocking questions.


### F4 Push

`git push -u origin overnight/2026-12-17` after V1–V8 (Asia/Jerusalem). No force-push. Did not push main or open/edit a PR. No `OVERNIGHT_BLOCKED.txt` written unless push fails.

### V1–V8 session commits (after prior tip `f5a1f87`)

1. `d326b9a` Correct U7 status to PARTIAL and add U7_STOP.
2. `0d27bf4` Add --contig-order lex/fai to haplotype bedMethyl pooler.
3. `66ab912` Map legacy mtDNA sample columns on extract; document U8 list.
4. `d406891` Add skipped-tests doc, draft number checker, December eQTL runner.
5. `809d478` Record V2 dry-run lex pool compare: identical decompressed SHA-256.
6. `544a35f` Add December eQTL run summary (outputs kept gitignored).
7. (this commit) V8 finish: StrEnum/compliance fixes + report finalize.

### F5 Summary

- Branch: `overnight/2026-12-17`
- Commits ahead of `origin/main`: print `git rev-list --count origin/main..HEAD` after push
- Per-task status (V1–V8): V1 DONE; V2 DONE; V3 DONE; V4 DONE (proposal); V5 DONE; V6 DONE; V7 DONE; V8 DONE
- U7 remains **PARTIAL** (historical fai-order byte compare)
- Tests (V8): **277 passed, 5 skipped, 3 warnings** (was 272/5 at U10)
- eQTL: n_significant_variants=12; n_host_genes=11; n_distinct_egenes=29; assert 44+3+0=47
- No PR opened/merged/edited (per brief R1)
- STOP files: `docs/overnight_stops/U7_STOP.md`; earlier T4/T6 remain

## X0–X8 follow-up

### X0 Preconditions — prior V1–V8 statuses (do not redo DONE)

| Task | Status at X0 |
|------|--------------|
| V1 | DONE |
| V2 | DONE |
| V3 | DONE |
| V4 | DONE |
| V5 | DONE (manifest completed; counts 12 / 11 / 29) |
| V6 | DONE |
| V7 | DONE |
| V8 | DONE (CI-equiv **277 passed / 5 skipped**) |

`git fetch origin` ok. U10 baseline was **272 passed / 5 skipped**. X2 skipped because V5 DONE with completed `outputs/eqtl_run_manifest.json` + `docs/eqtl_run_summary.md`.

| Task | Status | Produced | Blockers | Commands / real numbers |
|------|--------|----------|----------|-------------------------|
| X0 | DONE | this section | none | `git fetch origin`; V1–V8 all DONE listed above. |
| X1 | DONE | `scripts/curation/build_allele_direction_packets.py`; `tests/test_allele_direction_packets.py`; `docs/allele_direction_packets_README.md`; gitignored `outputs/allele_direction_packets/` | none | Curation worksheet 47 rows, alleles/PMIDs empty. Index **47** rows. Status counts from file: `has_candidates=10`, `no_candidates_found=37`, `lookup_failed=0`. Strand flag on 3 (rs6435326, rs3811952, rs155979). Curation not filled. |
| X2 | SKIPPED | — | — | V5 DONE + completed manifest (44+3+0=47; counts 12/11/29). |
| X3 | PARTIAL | `docs/mitocarta_input.md`; `docs/overnight_stops/X3_STOP.md`; local `data/external/Human.MitoCarta3.0.xls` + `PROVENANCE.md` (not committed) | lockfile openpyxl cannot read `.xls`; xlrd not installed | URL official `.xls`; size **10179584**; SHA-256 `e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2`; official page human genes **1136**; sheet/in-file counts unread. |
| X4 | DONE | `docs/clock_inputs_audit.md` | Zhou / probe CSV / fallback joblib / pyaging_data absent in this worktree | Primary model `sklearn.pipeline.Pipeline` → `ElasticNetCV`; 8000 features; joblib SHA-256 `8fcc1894…5c21`. pyaging fetches via Hugging Face (`pyaging/<clock>` or `lucascamillomd/pyaging-data`). |
| X5 | DONE | `docs/longread_vs_bisulfite_reproduction.md`; gitignored summary rewrite | worktree lacked `data/dryrun` → read-only symlink to original | Re-run exit 0; `diff` vs prior summary **empty**; all n=27578816 r=0.977356; clock n=7908 r=0.978443; temps under `/tmp` deleted. |
| X6 | DONE | `docs/ukb_protocol_gap_review.md` | none | `git show` @ `9833998` + checklist; cost-log columns marked NOT IN CHECKLIST; no invented field ids. |
| X7 | DONE | `docs/january_plan.md` | none | Ordered items 1–6 with blocker / input / acceptance / existing files. |
| X8 | DONE | this report finalize; push | none | ruff/mypy/compliance green after import fix; `uv run pytest -q -rs`: **283 passed, 4 skipped, 3 warnings**. Compare: U10 **272/5**; V8 **277/5**; X8 **283/4** (added 5 packet tests; Zhou manifest skip became a pass via dry-run symlink). Hygiene: `git rev-list --count origin/main..HEAD` printed below; no `data/`/`outputs/`/`analysis/` paths; no file >1MB in diff. |

### X8 numbers detail

| Check | Result |
|-------|--------|
| `uv run ruff check src scripts tests` | All checks passed |
| `uv run mypy src/rogen_aging` | Success: 76 source files |
| `./scripts/dev/ukbb_ci_compliance_audit.sh` | No blocking violations |
| `uv run pytest -q -rs` | **283 passed, 4 skipped, 3 warnings** |
| Skips | samtools×2; pod5-unscanned fixture; `snps_validated.csv` missing (Zhou skip no longer active while `data/dryrun` symlink present) |

`git rev-list --count origin/main..HEAD` after X8 push tip `7fe4a44`: **41**.

### Morning commands

```bash
cd /Users/mityatoren/code/rogen-overnight
git fetch origin
git log --oneline origin/main..overnight/2026-12-17
git rev-list --count origin/main..HEAD
uv sync --extra dev --extra seq
uv run pytest -q -rs
uv run ruff check src scripts tests
uv run mypy src/rogen_aging
./scripts/dev/ukbb_ci_compliance_audit.sh
uv run python scripts/curation/build_allele_direction_packets.py   # resumes PubMed; writes gitignored outputs/
# X2 skipped when V5 manifest present; else: uv run python scripts/eqtl/run_december_eqtl.py
```

### Questions for me

None new beyond binding prior decisions (lex contig default; U8 mtDNA schema; keep duplicate eQTL/pool implementations; allele/direction only from publications).

Optional later (non-blocking): add lockfile `.xls` reader (e.g. xlrd) so MitoCarta sheet/gene counts can be verified from the official `.xls` without converting the Broad file.

## Session Y (Y0–Y9)

### Y0 Preconditions

`git fetch origin` ok.
`git status`: clean (nothing to commit, working tree clean).
Tip SHA at Y0: `539aa25d5a61f1987c33c266c02f2a2c797d598c` (`overnight/2026-12-17`).

Earlier-task status snapshot (from this report; do not redo DONE):

| Task | Status |
|------|--------|
| T1 | DONE |
| T2 | DONE |
| T3 | DONE |
| T4 | STOPPED |
| T5 | DONE |
| T6 | PARTIAL |
| T7 | STOPPED |
| T8 | DONE |
| T9 | DONE |
| U1–U6 | DONE |
| U7 | PARTIAL |
| U8–U10 | DONE |
| V1–V8 | DONE |
| X0 | DONE |
| X1 | DONE |
| X2 | SKIPPED |
| X3 | PARTIAL |
| X4–X8 | DONE |

| Task | Status | Produced | Blockers | Commands / real numbers |
|------|--------|----------|----------|-------------------------|
| Y0 | DONE | this section | none | fetch ok; clean; tip `539aa25`. |
| Y1 | DONE | `docs/eqtl_run_audit.md` | none | Assert **PASS** 44+3+0=47; unaccounted []; 12/11/29 = n_significant_variants / n_host_genes / n_distinct_egenes; failed pairs 0 (no retry); 14 datasets each in r7. |
| Y2 | DONE | `scripts/curation/enrich_allele_direction_leads.py`; `tests/test_allele_direction_leads.py`; README; gitignored packet/index update | none | Index **47** rows. `lead_status` from file: has_leads=**25**, no_leads_found=**22**, lookup_failed=**0**. Zero leads all three sources=**22**. X1 PubMed still has_candidates=10 / no_candidates_found=37. Strand flag kept on 3. Curation not filled (R14). Retrieval UTC `2026-12-17T21:35:25Z` (Asia/Jerusalem 23:35). |
| Y3 | STOPPED | `docs/overnight_stops/Y3_STOP.md`; `docs/mitocarta_input.md` updated | no soffice/libreoffice; no xlrd in lockfile | `.xls` SHA-256 `e6ada0ae…5505f2`; one-liner `soffice --headless --convert-to xlsx --outdir data/external data/external/Human.MitoCarta3.0.xls`. |
| Y4 | DONE | pysam BAM tests in `tests/test_intake.py`; `docs/skipped_tests.md` | none | Listed 5 historical skips; left samtools skips; +2 pysam tests. Logic falls back to pysam (no STOP). |
| Y5 | DONE | `docs/input_hash_ledger.md` | none | EXISTS+DOES NOT EXIST paths; participant BAM/CRAM hash-only; no data committed. |
| Y6 | DONE | `docs/input_manifest_corrections.md` | none | Proposal only; includes MitoCarta `.xls` vs `.xlsx`; INPUT_MANIFEST not edited. |
| Y7 | DONE | `docs/inputs_i_must_supply.md` | none | From clock audit + mtDNA REQUEST + january_plan only. |
| Y8 | DONE | `docs/december_report_facts.md`; `docs/december_technical_report_DRAFT.md` | none | Facts+draft refreshed; Y1 PASS so eQTL association counts included; `check_report_numbers.py` unmatched=**0**. |
| Y9 | DONE | this finalize; push | none | ruff/mypy/compliance green; `uv run pytest -q -rs`: **291 passed, 4 skipped, 3 warnings**. vs U10 **272/5**; X8 **283/4**. |

### Y9 CI-equivalent

| Check | Result |
|-------|--------|
| `uv run ruff check src scripts tests` | All checks passed |
| `uv run mypy src/rogen_aging` | Success: 76 source files |
| `./scripts/dev/ukbb_ci_compliance_audit.sh` | No blocking violations |
| `uv run python scripts/dev/check_report_numbers.py` | unmatched=0 (draft_numbers_checked=143) |
| `uv run pytest -q -rs` | **291 passed, 4 skipped, 3 warnings** |
| Active skips | samtools×2; pod5 unscanned fixture; `snps_validated.csv` missing |

`git rev-list --count origin/main..HEAD` after Y9 push tip `77dc378`: **45**.

### Morning commands

```bash
cd /Users/mityatoren/code/rogen-overnight
git fetch origin
git log --oneline origin/main..overnight/2026-12-17
git rev-list --count origin/main..HEAD
uv sync --extra dev --extra seq
uv run pytest -q -rs
uv run ruff check src scripts tests
uv run mypy src/rogen_aging
./scripts/dev/ukbb_ci_compliance_audit.sh
uv run python scripts/dev/check_report_numbers.py
uv run python scripts/curation/enrich_allele_direction_leads.py   # resumes secondary leads; gitignored outputs/
# MitoCarta (user machine with LibreOffice):
# soffice --headless --convert-to xlsx --outdir data/external data/external/Human.MitoCarta3.0.xls
```

### Questions for me

None blocking. Binding priors unchanged (lex contig default; U8 mtDNA schema; keep duplicate clients/scripts; R14 allele/direction only from original publications).

Optional (non-blocking): run LibreOffice convert for MitoCarta `.xls`→`.xlsx` on a machine with `soffice`, then record both SHA-256 + openpyxl gene count vs 1136.

