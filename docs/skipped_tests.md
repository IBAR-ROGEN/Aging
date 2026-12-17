# Skipped tests — HEAD vs `a90cae9`

Recorded on `overnight/2026-12-17` (Asia/Jerusalem). Throwaway worktree at
`a90cae9` was used for the baseline run and then removed.

## Commands

| Ref | Command | Result line |
|-----|---------|-------------|
| HEAD (`overnight/2026-12-17`) | `uv run pytest -q -rs` | **275 passed, 5 skipped, 3 warnings** |
| `a90cae9` (detached throwaway worktree) | `uv run pytest -q -rs` | **247 passed, 5 skipped, 3 warnings** |

## The five skips (identical reasons at both refs)

| # | Node id / location | Skip reason |
|---|--------------------|-------------|
| 1 | `tests/test_intake.py:197` | `samtools is not installed` |
| 2 | `tests/test_intake.py:254` | `pod5 is installed; this fixture only covers the unscanned path` |
| 3 | `tests/test_intake.py:448` | `samtools is not installed` |
| 4 | `tests/test_ont_clock_site_coverage.py:172` | `Zhou manifest download is not in data/dryrun` |
| 5 | `tests/test_overlap_enrichment.py:17` | `snps_validated.csv missing` |

**New skips vs `a90cae9`:** **0** (same five reasons). Passed count rose on HEAD because overnight tests were added; skips did not.

## `test_command_consistency` (V6)

Re-read `docs/test_command_consistency.md` against `.github/workflows/ci.yml`.
No additional edits required in branch-created files for path-list mismatches
beyond the U5 fix already recorded (`docs/pr12_description_draft.md`).
Pre-existing non-branch docs with matrix mismatches were left unchanged.
