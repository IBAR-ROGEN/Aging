# Draft PR #12 description (not posted)

**PR:** https://github.com/IBAR-ROGEN/Aging/pull/12  
**Title:** Align the repo with the UK Biobank third-party code policy  
**State at draft time:** merged (`ba35054`, 2026-12-16 18:19 IST)  
**Draft purpose:** updated description for records / possible retro-edit; **do not post** unless a human asks.  
**Test numbers:** from `uv run pytest -q -rs` on `/Users/mityatoren/code/rogen_aging` @ `0004bb4` (`fix/ci-omitted-tests-mypy`), 2026-12-16 ~23:32 IST.

---

## Summary

- States clearly that this repo holds no UK Biobank participant-level data; synthetic/mock generators and fixtures are marked and documented (how values are drawn, which code writes them).
- Pre-commit hook and CI UKB compliance audit fail on 7-digit ids in eid/participant columns, DNAnexus ids, `/mnt/project` paths, UKB field-id columns, saved outputs under `notebooks/05_ukb_exploration/`, and UKB mentions in notebook text outputs. Extra sensitive extensions are blocked unless listed in `config/sensitive_extension_allowlist.txt`.
- Adds `docs/UKB_POLICY_CHECKLIST.md` as the pre-push checklist. Documents that the UK Biobank Git Audit Tool (AMS portal) is **not** in this repository and was **not** run from here.
- Clock / bisulfite tooling on the same branch history: streaming Bismark `.cov` reads (`src`/`ont_vs_bisulfite_genomewide`), long-read vs bisulfite comparison script, haplotype bedMethyl merge, plus `tests/test_bismark_cov_reader.py`.
- POD5 metadata repro script and intake edge-case tests; `docs/branch_status.md` for local branch inventory at the time.

## Test plan (counts from this machine, this run)

- [x] `uv run pytest -q -rs` → **249 passed, 3 skipped, 0 failed** (33.17s)
- [ ] `uv run ruff check src scripts tests` — not re-run in this inventory pass
- [ ] `./scripts/dev/ukbb_ci_compliance_audit.sh` — not re-run in this inventory pass
- [ ] Run the UK Biobank Git Audit Tool from the AMS portal (tool not in repo)

### Skips observed in this run

1. `tests/test_intake.py::test_bam_read_group_rewrite` — `samtools is not installed`
2. `tests/test_intake.py::test_pod5_without_package_is_not_described_as_clean` — `pod5 is installed; this fixture only covers the unscanned path`
3. `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten` — `samtools is not installed`

**samtools on this machine:** no.

## Open items

1. **AMS Git Audit Tool** — still required from the AMS portal before relying on a “green” compliance story for push/release; not runnable from this checkout.
2. **samtools** — install on CI/dev machines if the two BAM `@RG` rewrite intake tests should run instead of skip.
3. **Coverage gaps** from the PR #12 clock/bisulfite additions: `scripts/clock/compare_longread_vs_bisulfite.py` and `scripts/clock/merge_haplotype_bedmethyl.py` have no dedicated tests under `tests/`.
4. Follow-on CI work (`fix/ci-omitted-tests-mypy`: config/methylation preflight + mypy in CI) is outside this merged PR’s diff; keep descriptions separate.

## Local edits note

On this worktree at draft time there were **no unstaged/untracked** clock or bisulfite file changes to include in the PR. See `/Users/mityatoren/code/rogen_aging/docs/local_edits_report.md`.
