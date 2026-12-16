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

## Questions for me

(none yet)
