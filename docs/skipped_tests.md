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

## Y4 note (samtools skips left in place)

The five historical skip reasons above remain the documented baseline. On HEAD after X8, the Zhou-manifest skip may be inactive while `data/dryrun` is symlinked to the original checkout (then **4** active skips: samtools×2, pod5 unscanned fixture, `snps_validated.csv`).

Samtools-gated tests are **unchanged** (still skip when `samtools` is absent):

- `tests/test_intake.py::test_bam_read_group_rewrite`
- `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten`

New pysam synthetic BAM tests cover the same RG rewrite logic via `_pysam_reheader` (samtools hidden with monkeypatch):

- `tests/test_intake.py::test_bam_read_group_rewrite_via_pysam`
- `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten_via_pysam`

Intake rewrite prefers samtools when present, else pysam (`src/rogen_aging/intake/rewrite.py::_rewrite_alignment`). No STOP: logic does not require the samtools binary exclusively.

## `test_command_consistency` (V6)

Re-read `docs/test_command_consistency.md` against `.github/workflows/ci.yml`.
No additional edits required in branch-created files for path-list mismatches
beyond the U5 fix already recorded (`docs/pr12_description_draft.md`).
Pre-existing non-branch docs with matrix mismatches were left unchanged.
