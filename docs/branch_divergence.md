# Branch divergence — `overnight/2026-12-17`

Recorded from worktree `/Users/mityatoren/code/rogen-overnight` at HEAD `1f4aaad`.
Method: `git fetch origin` for named refs; `git rev-list --left-right --count <ref>...HEAD`;
`git diff --name-status <ref>...HEAD`; conflict probe via
`git merge-tree --write-tree --name-only --messages HEAD <ref>` and confirmatory
`git merge --no-commit --no-ff <ref>` inside a throwaway detached worktree that was
deleted afterward. No real merge was kept.

Left/right columns of `--left-right --count <ref>...HEAD` mean:
commits reachable from `<ref>` but not HEAD / commits reachable from HEAD but not `<ref>`.

## Summary table

| Ref | Tip | Only on ref | Only on HEAD | Differing paths (`name-status` count) | Conflict paths (merge-tree) |
|-----|-----|-------------|--------------|----------------------------------------|-----------------------------|
| `origin/main` | `556bf92` | 1 | 16 | 28 | none (exit 0) |
| `origin/feature/eqtl-tabix-client` | `7f4bff0` | 2 | 16 | 28 | 5 paths (exit 1) |
| `origin/feature/allele-direction-worklist` | `f329275` | 3 | 16 | 28 | none (exit 0; `.gitignore` auto-merged) |
| `origin/feature/mtdna-validation-samples` | `7d9d77d` | 2 | 16 | 28 | none (exit 0; `.gitignore` auto-merged) |
| `origin/docs/ukb-rap-protocols` | `9833998` | 2 | 16 | 28 | `.gitignore` (exit 1) |
| `origin/chore/sept-followup-to-main` | `82623fd` | 1 | 28 | 71 | `scripts/clock/pool_wf_mods_bedmethyl.py` (exit 1) |

## Commit-count correction vs earlier overnight report

Earlier F3/F5 text said `git log --oneline origin/main..HEAD` was 12 or 15.
Re-count at this HEAD:

```text
$ git log --oneline origin/main..HEAD | wc -l
16
```

The 16 commits (newest first):

1. `1f4aaad` Record U1: no Actions runs for overnight branch.
2. `f8063c5` Correct overnight commit counts in F5 summary.
3. `ed168cc` Record successful overnight branch push in run report.
4. `2db4d2b` Finalize overnight run report with CI and hygiene checks.
5. `fa6bd27` Apply ruff fixes to recovered bedMethyl pool script.
6. `559f5d0` Refresh December report facts from named sources.
7. `abbe03d` Avoid absolute path literals in bedMethyl dry-run test.
8. `2a75f79` Recover bedMethyl pool script and add fai-ordered re-implementation.
9. `8c3ecb8` Request public mtDNA haplogroup validation samples.
10. `869dd58` Record allele-direction status without inferring effects.
11. `8948e57` Add EqtlTabixClient with local fixtures and 3x2 smoke notes.
12. `e2547c4` Record T4 stop: UKB protocols already on another branch.
13. `2576d9d` Document where missing overnight artifacts already live.
14. `9d466de` Refresh local-edits hygiene report and PR 12 draft.
15. `0db6c3e` Add December 1–16 activity timeline from git and filesystem.
16. `a90cae9` Add December inventory report facts and PR #12 local drafts.

Only on `origin/main` (not in HEAD): `556bf92` Merge pull request #9 from IBAR-ROGEN/fix/ci-omitted-tests-mypy.
Merge-base with `origin/main`: `0004bb4`.

## Per-ref detail

### `origin/main` (`556bf92`)

- Left/right: `1 16`
- Only on ref: `556bf92` Merge pull request #9 …
- Conflict paths: none
- Differing paths (28): `.gitignore`; docs overnight set (`allele_direction_status.md`,
  `ams_git_audit_tool_search.txt`, `december_activity_timeline.csv/.md`,
  `december_report_facts.md`, `eqtl_smoke_test.md`, `local_edits_report.md`,
  `mtdna_validation_samples_REQUEST.md`, `overnight_run_report.md`,
  `overnight_stops/T4_STOP.md`, `overnight_stops/T6_STOP.md`,
  `pool_bedmethyl_dryrun_compare.md`, `pr12_description_draft.md`, `where_is_what.md`);
  `pyproject.toml`; `scripts/clock/pool_bedmethyl_haplotypes.py`;
  `scripts/clock/pool_wf_mods_bedmethyl.py`; `scripts/eqtl/query_eqtl_catalogue.py`;
  `scripts/eqtl/smoke_eqtl_tabix.py`; `src/rogen_aging/eqtl/*`;
  `tests/fixtures/eqtl_tabix/build_fixture.py`; `tests/test_eqtl_tabix_client.py`;
  `tests/test_pool_bedmethyl_haplotypes.py`; `tests/test_query_eqtl_catalogue.py`; `uv.lock`

### `origin/feature/eqtl-tabix-client` (`7f4bff0`)

- Left/right: `2 16`
- Only on ref: `7f4bff0` Add EqtlTabixClient…; `556bf92` Merge PR #9
- Conflict paths (5):
  - `scripts/eqtl/query_eqtl_catalogue.py` (content)
  - `scripts/eqtl/smoke_eqtl_tabix.py` (add/add)
  - `src/rogen_aging/eqtl/client.py` (add/add)
  - `src/rogen_aging/eqtl/stats.py` (add/add)
  - `tests/test_eqtl_tabix_client.py` (add/add)
- Differing path count: 28 (same overnight-side set as vs main; both sides also
  touch eQTL client files — see conflicts)

### `origin/feature/allele-direction-worklist` (`f329275`)

- Left/right: `3 16`
- Only on ref: `f329275` Refresh allele-direction status…; `5c00471` Add allele-direction
  curation worklist…; `556bf92` Merge PR #9
- Conflict paths: none (`.gitignore` auto-merged)
- Differing path count: 28

### `origin/feature/mtdna-validation-samples` (`7d9d77d`)

- Left/right: `2 16`
- Only on ref: `7d9d77d` Document missing public mtDNA…; `556bf92` Merge PR #9
- Conflict paths: none (`.gitignore` auto-merged)
- Differing path count: 28

### `origin/docs/ukb-rap-protocols` (`9833998`)

- Left/right: `2 16`
- Only on ref: `9833998` Add UKB RAP analysis, access, and cost-log protocols.; `556bf92` Merge PR #9
- Conflict paths: `.gitignore` (content)
- Differing path count: 28

### `origin/chore/sept-followup-to-main` (`82623fd`)

- Left/right: `1 28`
- Only on ref: `82623fd` Add bedMethyl pooling script and saved eQTL Catalogue HTML indexes.
- Conflict paths: `scripts/clock/pool_wf_mods_bedmethyl.py` (add/add)
- Differing path count: 71 (broader history divergence; includes CI, UKB policy docs,
  synthetic fixtures, and overnight additions)

## Notes

- R13: this document does not choose between duplicate implementations.
- Throwaway worktree path used for confirmatory merges was under `/tmp/` and removed
  with `git worktree remove --force` after probes.
