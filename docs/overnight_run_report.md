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
| V1 | DONE | `docs/overnight_stops/U7_STOP.md`; U7 status honesty in this report + `docs/pool_bedmethyl_dryrun_compare.md` | none | U7 corrected DONE→PARTIAL; STOP file quotes exact fai-order merge error. |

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

U6 locally ran fixture write + july `--demo` + integrative regen (no Actions upload/download). See `docs/pipeline_smoke_local.md`.

### F3 Diff hygiene vs `origin/main` (recorded)

- `git log --oneline origin/main..HEAD`: recount after each push; see F5 tip SHA
- `git diff --stat origin/main..HEAD` (U10): 39 files changed, 3992 insertions(+), 129 deletions(-)
- No paths under `data/`, `outputs/`, or `analysis/` in the diff name list
- No file in the diff over 1 MB
- No obvious secret-like strings matched by search on the diff


### Morning commands

```bash
cd /Users/mityatoren/code/rogen-overnight
git fetch origin
git log --oneline origin/main..overnight/2026-12-17
uv sync --extra dev --extra seq
uv run pytest -q -rs
uv run ruff check src scripts tests
uv run mypy src/rogen_aging
./scripts/dev/ukbb_ci_compliance_audit.sh
uv run validate_mtdna_samples --help
```

### Questions for me

See top-level **Questions for me** (resolved for V1–V8).


### F4 Push

`git push -u origin overnight/2026-12-17` succeeded after U1–U10 (Asia/Jerusalem). No force-push. Did not push main or open/edit a PR. No `OVERNIGHT_BLOCKED.txt` written. Tip SHA is the branch HEAD after the last push (see `git rev-parse overnight/2026-12-17`).

### U1–U10 session commits (after prior tip `f8063c5`)

1. `1f4aaad` Record U1: no Actions runs for overnight branch.
2. `c6bd1fa` Document branch divergence and correct main commit count.
3. `50ea58b` Add eQTL and bedMethyl pool comparison reports.
4. `829cfa2` Record U4: POD5 metadata silent-scan failure already fixed.
5. `eca88f9` Document skipped tests, pysam wheels, and pytest path consistency.
6. `edc9ace` Record local pipeline-smoke fixture and integrative runs.
7. `d957bec` Update dry-run bedMethyl compare after failed fai-order merge.
8. `d12e23b` Add mtDNA validation-samples schema gate and CLI.
9. `b9cd511` Add December technical report draft from facts sheet.
10. `fb3f8c6` Finalize overnight U1–U10 run report after CI-equivalent checks.
11. `3c5791d` Record successful U1–U10 overnight branch push.
12. `4d7946f` Polish overnight report with session commit list and tip SHA.
13. (this commit) Final tip SHA sync for F4/F5 wording.

### F5 Summary

- Branch: `overnight/2026-12-17`
- Commits ahead of `origin/main`: run `git rev-list --count origin/main..HEAD` on the tip after push
- Per-task status (U1–U10): U1 DONE; U2 DONE; U3 DONE; U4 DONE; U5 DONE; U6 DONE; U7 **PARTIAL** (byte compare blocked; see `docs/overnight_stops/U7_STOP.md`); U8 DONE; U9 DONE; U10 DONE
- Tests (U10): **272 passed, 5 skipped, 3 warnings**; collect-only **277**
- No PR opened/merged/edited (per brief R1)
- STOP files: `docs/overnight_stops/U7_STOP.md` (V1 honesty); earlier T4/T6 STOP files remain

