# Local edits report — clock and bisulfite

**Generated:** 2026-12-17 00:02 IST (Asia/Jerusalem)  
**Original checkout:** `/Users/mityatoren/code/rogen_aging`  
**Original branch / HEAD:** `docs/december-report-facts` @ `a90cae9`  
**Worktree (this report’s pytest):** `/Users/mityatoren/code/rogen-overnight` @ `overnight/2026-12-17`  
**Scope:** unstaged and untracked changes in the original checkout only. No commit / stash / discard / merge / rebase / push was performed on the original checkout.

## Verdict

There are **no unstaged and no untracked** tracked-path changes in the original checkout. `git status --short` (without `--ignored`) is empty. Clock and bisulfite tooling from commit `6cef0dc` is already committed (merged via PR #12 as `ba35054`).

Ignored paths only (examples from `git status --short --ignored`): `.venv/`, `.mypy_cache/`, `.pytest_cache/`, `.r-env/`, `.env`, `.DS_Store`, and various `analysis/` / `data/` / `outputs/` artifacts. Those are not pending clock/bisulfite source edits.

## Unstaged / untracked inventory (clock & bisulfite)

| File | Lines +/− | Task | Test coverage | Notes |
|------|-----------|------|---------------|-------|
| *(none)* | — | — | — | `git status --porcelain` empty for tracked paths; `git diff --numstat` empty |

Commands: `git status --short`, `git diff --stat`, `git diff --numstat`, `git ls-files --others --exclude-standard` in `/Users/mityatoren/code/rogen_aging` — all empty for non-ignored paths.

## Context: clock/bisulfite already committed (`6cef0dc`, not dirty)

These are **not** local edits to decide on. Line counts from `git show --numstat 6cef0dc` in the worktree:

| File | Lines +/− | Task | Test coverage |
|------|-----------|------|---------------|
| `scripts/clock/compare_longread_vs_bisulfite.py` | +740 / −0 | Long-read vs bisulfite comparison | No dedicated test under `tests/` found by name |
| `scripts/clock/merge_haplotype_bedmethyl.py` | +638 / −0 | bedMethyl haplotype merge | No dedicated test under `tests/` found by name |
| `scripts/clock/ont_vs_bisulfite_genomewide.py` | +92 / −16 | Bismark `.cov` streaming | Yes — `tests/test_bismark_cov_reader.py` |
| `tests/test_bismark_cov_reader.py` | +63 / −0 | Bismark `.cov` reader tests | Is the test file |

Also present only as bytecode in the original checkout (source absent): `scripts/clock/__pycache__/pool_wf_mods_bedmethyl.cpython-310.pyc` (size 6054 bytes; mtime from `ls`: Nov 24 15:29). Not an unstaged edit; listed for hygiene.

## AMS Git Audit Tool

**Not found as a runnable tool in this repository.**

`docs/UKB_POLICY_CHECKLIST.md` states the UK Biobank Git Audit Tool must be run from the AMS portal, is not in this repository, and cannot be run from here. The tool was **not** run.

Raw search output: `docs/ams_git_audit_tool_search.txt` (this worktree). Related in-repo items (not AMS): `scripts/dev/ukbb_ci_compliance_audit.sh`; mock wrapper text in `notebooks/03_validation_and_compliance/UKB_Compliance_Auditor.ipynb`.

## Pytest (`uv run pytest -q -rs`)

Run in worktree after `uv sync --extra dev --extra seq`.

**Summary:** `247 passed, 5 skipped, 3 warnings` in 34.44s (exit 0).  
**Collect-only:** `252 tests collected` (`uv run pytest --collect-only -q`).

Raw log: `/tmp/pytest_q_rs_overnight.txt` (session temp; not committed).

### Skipped tests

| # | Test | Skip reason (from pytest) |
|---|------|---------------------------|
| 1 | `tests/test_intake.py::test_bam_read_group_rewrite` | `samtools is not installed` |
| 2 | `tests/test_intake.py::test_pod5_without_package_is_not_described_as_clean` | `pod5 is installed; this fixture only covers the unscanned path` |
| 3 | `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten` | `samtools is not installed` |
| 4 | `tests/test_ont_clock_site_coverage.py::...` (line 172) | `Zhou manifest download is not in data/dryrun` |
| 5 | `tests/test_overlap_enrichment.py` (line 17) | `snps_validated.csv missing` |

### samtools

**No** — `command -v samtools` empty on this machine. Nothing was installed.

## PR #12 description draft

Draft (not posted): `docs/pr12_description_draft.md`  
Live API check 2026-12-17: PR #12 `state=closed`, `merged=true`, `merge_commit_sha=ba35054207a378af6e37a0767c3cf08aeca9d025`, `merged_at=2026-12-16T16:19:04Z` (18:19 Asia/Jerusalem). URL: https://github.com/IBAR-ROGEN/Aging/pull/12

## Open items (for a human)

1. AMS Git Audit Tool still needs a human run from the AMS portal (not available in-repo).
2. Two intake BAM tests stay skipped until samtools is present.
3. No dirty clock/bisulfite files to triage in the original checkout at this snapshot.
