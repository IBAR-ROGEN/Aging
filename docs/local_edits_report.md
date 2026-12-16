# Local edits report — clock and bisulfite

**Generated:** 2026-12-16 23:32 IST (Asia/Jerusalem)  
**Checkout:** `/Users/mityatoren/code/rogen_aging`  
**Branch:** `fix/ci-omitted-tests-mypy` @ `0004bb4` (tracks `origin/fix/ci-omitted-tests-mypy`)  
**Scope:** unstaged and untracked changes only (this worktree). No commit / stash / discard / merge / rebase / push was performed.

## Verdict

There are **no unstaged and no untracked** changes to clock or bisulfite code in this worktree. `git status` is clean aside from ignored caches/env (`.mypy_cache`, `.pytest_cache`, `.r-env`, `.DS_Store`, `.env`) and gitignored `outputs/*` artifacts written during this inventory.

The human has nothing clock/bisulfite-related pending to commit or discard from dirty files here. Clock/bisulfite work from PR #12 is already committed and merged (`ba35054`).

## Unstaged / untracked inventory (clock & bisulfite)

| File | Lines +/− | Task (from names / recent commits) | Test coverage | Notes |
|------|-----------|--------------------------------------|---------------|-------|
| *(none)* | — | — | — | `git status --porcelain` empty for `scripts/clock/`, `src/rogen_aging/clock/`, bisulfite/Bismark tests and related paths |

Porcelain re-check (clock/bisulfite paths): empty.

## Context: clock/bisulfite already landed in PR #12 (committed, not dirty)

These are **not** local edits to decide on; listed so the empty inventory is not mistaken for “the work never landed.”

| File | Lines +/− (vs PR #12 merge parents) | Task | Test coverage |
|------|--------------------------------------|------|---------------|
| `scripts/clock/compare_longread_vs_bisulfite.py` | +740 / −0 | Long-read vs bisulfite comparison (`6cef0dc`, PR #12 / `docs/ukb-policy-alignment`) | **No dedicated test** found under `tests/` |
| `scripts/clock/merge_haplotype_bedmethyl.py` | +638 / −0 | bedMethyl haplotype merge (`6cef0dc`, PR #12) | **No dedicated test** found under `tests/` |
| `scripts/clock/ont_vs_bisulfite_genomewide.py` | +92 / −16 | Bismark `.cov` streaming + genome-wide ONT vs bisulfite (`6cef0dc`) | **Yes** — `tests/test_bismark_cov_reader.py` |
| `src/rogen_aging/clock/data.py` | +14 / −1 | Clock data loading tweaks in PR #12 | Exercised indirectly by clock eval/benchmark tests; not a dedicated unit for the PR #12 delta alone |
| `scripts/clock/evaluate_methylation_clock.py` | +10 / −1 | Clock eval script tweak in PR #12 | **Yes** — `tests/test_evaluate_methylation_clock.py` |
| `tests/test_bismark_cov_reader.py` | +63 / −0 | Bismark `.cov` reader tests (`6cef0dc`) | Is the test file |

## AMS Git Audit Tool

**Not found as a runnable tool in this repository.**

`docs/UKB_POLICY_CHECKLIST.md` states the UK Biobank Git Audit Tool must be run from the AMS portal, is not in this repo, and cannot be run from here. Per stop conditions, no external search/install was attempted and the tool was **not** run.

Search note saved at: `/Users/mityatoren/code/rogen_aging/outputs/ams_git_audit_tool_search.txt`  
(Related in-repo audits — not AMS — include `scripts/dev/ukbb_ci_compliance_audit.sh` and the mock wrapper in `notebooks/03_validation_and_compliance/UKB_Compliance_Auditor.ipynb`.)

## Pytest (`uv run pytest -q -rs`)

**Summary from this run:** `249 passed, 3 skipped, 3 warnings` in 33.17s (exit 0).

Raw log: `/Users/mityatoren/code/rogen_aging/outputs/pytest_q_rs.txt`

### Three skipped tests

| # | Test | Skip reason |
|---|------|-------------|
| 1 | `tests/test_intake.py::test_bam_read_group_rewrite` (line 197) | `samtools is not installed` |
| 2 | `tests/test_intake.py::test_pod5_without_package_is_not_described_as_clean` (line 254) | `pod5 is installed; this fixture only covers the unscanned path` |
| 3 | `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten` (line 448) | `samtools is not installed` |

### samtools

**No** — `which samtools` / `command -v samtools` both empty on this machine. Nothing was installed.

## PR #12 description draft

Draft (not posted): `/Users/mityatoren/code/rogen_aging/docs/pr12_description_draft.md`

PR #12 is already **merged** (2026-12-16 18:19 IST / `ba35054`). Draft refreshes summary, real test counts from this run, and open items.

## Open items (for the human)

1. AMS Git Audit Tool still needs a human run from the AMS portal (not available in-repo).
2. Two intake BAM tests stay skipped until samtools is present.
3. No dirty clock/bisulfite files to triage in this worktree; follow-on CI work lives on committed branch `fix/ci-omitted-tests-mypy` (not part of this dirty-file inventory).
