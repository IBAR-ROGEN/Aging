# Draft PR #12 description (not posted)

**PR:** https://github.com/IBAR-ROGEN/Aging/pull/12  
**Title:** Align the repo with the UK Biobank third-party code policy  
**Live state (GitHub API, overnight session):** `closed`, `merged=true`, merge commit `ba35054207a378af6e37a0767c3cf08aeca9d025`, `merged_at=2026-12-16T16:19:04Z` (18:19 Asia/Jerusalem). Head ref `docs/ukb-policy-alignment` @ `6cef0dc`; base `main`.  
**Draft purpose:** updated description for records; **do not post** unless a human asks.  
**Test numbers:** from `uv run pytest -q -rs` on worktree `/Users/mityatoren/code/rogen-overnight` @ `overnight/2026-12-17` after `uv sync --extra dev --extra seq`, 2026-12-17 ~00:02 IST.

---

## Summary

- States clearly that this repo holds no UK Biobank participant-level data; synthetic/mock generators and fixtures are marked and documented.
- Pre-commit hook and CI UKB compliance audit fail on 7-digit ids in eid/participant columns, DNAnexus ids, `/mnt/project` paths, UKB field-id columns, saved outputs under `notebooks/05_ukb_exploration/`, and UKB mentions in notebook text outputs. Extra sensitive extensions are blocked unless listed in `config/sensitive_extension_allowlist.txt`.
- Adds `docs/UKB_POLICY_CHECKLIST.md` as the pre-push checklist. Documents that the UK Biobank Git Audit Tool (AMS portal) is **not** in this repository and was **not** run from here.
- Clock / bisulfite tooling on the same branch history (`6cef0dc`): streaming Bismark `.cov` reads, long-read vs bisulfite comparison script, haplotype bedMethyl merge, plus `tests/test_bismark_cov_reader.py`.
- POD5 metadata repro script and intake edge-case tests; `docs/branch_status.md` for local branch inventory at the time.

## Test plan (counts from this machine, this overnight worktree run)

- [x] `uv run pytest -q -rs` → **247 passed, 5 skipped, 0 failed** (34.44s); collect-only **252**
- [ ] `uv run ruff check src scripts tests` — not re-run in this T2 pass
- [ ] `./scripts/dev/ukbb_ci_compliance_audit.sh` — not re-run in this T2 pass
- [ ] Run the UK Biobank Git Audit Tool from the AMS portal (tool not in repo)

### Skips observed in this run

1. `tests/test_intake.py::test_bam_read_group_rewrite` — `samtools is not installed`
2. `tests/test_intake.py::test_pod5_without_package_is_not_described_as_clean` — `pod5 is installed; this fixture only covers the unscanned path`
3. `tests/test_intake.py::test_bam_read_group_sm_alias_is_rewritten` — `samtools is not installed`
4. `tests/test_ont_clock_site_coverage.py` (line 172) — `Zhou manifest download is not in data/dryrun`
5. `tests/test_overlap_enrichment.py` (line 17) — `snps_validated.csv missing`

**samtools on this machine:** no.

## Open items

1. **AMS Git Audit Tool** — still required from the AMS portal; not runnable from this checkout.
2. **samtools** — install on CI/dev machines if the two BAM `@RG` rewrite intake tests should run instead of skip.
3. **Coverage gaps** from the PR #12 clock/bisulfite additions: `scripts/clock/compare_longread_vs_bisulfite.py` and `scripts/clock/merge_haplotype_bedmethyl.py` have no dedicated tests under `tests/` (by name search).
4. U5 re-measure: the same **5** skips appear at worktree base `a90cae9` and on this overnight HEAD (not a new +2 vs a “3 skipped” baseline). Two of the five name missing local dry-run/analysis paths (`Zhou` manifest; `snps_validated.csv`).

## Local edits note

On the original checkout at draft time there were **no unstaged/untracked** clock or bisulfite file changes. See `docs/local_edits_report.md`.
