# T4 STOP — UK Biobank protocols

**Status:** STOPPED (duplicate skip per T3)

## What was skipped

Did not write:

- `docs/UKB_ANALYSIS_PROTOCOL.md`
- `docs/UKB_RAP_ACCESS_PROTOCOL.md`
- `docs/UKB_COST_LOG_PROTOCOL.md`

## Why

T3 (`docs/where_is_what.md`) found all three on branch `origin/docs/ukb-rap-protocols` at commit `9833998` (“Add UKB RAP analysis, access, and cost-log protocols.”). Overnight rules: do not cherry-pick; do not write duplicates when T3 found them.

## Template CSV

`docs/templates/ukb_cost_log_template.csv` was **not found** in git history (T3). It was also **not written** here because a column schema is **NOT IN CHECKLIST** (`docs/UKB_POLICY_CHECKLIST.md` has no cost-log columns). `outputs/ukb_cost_estimate.md` in the original checkout (read-only) also states cost logging is missing and does not define columns. Inventing headers would violate the no-fabrication rule.

Related (not copied): `origin/docs/ukb-rap-protocols` also has `outputs/ukb_cost_log.csv` (header bootstrap on that branch).

## Inputs checked

- `docs/UKB_POLICY_CHECKLIST.md` — present on this worktree HEAD
- `/Users/mityatoren/code/rogen_aging/outputs/ukb_cost_estimate.md` — present (read-only); Stage 2 not run; no cost figure; protocols/cost-log described as missing at the time that estimate was written

## Stage 1 / Stage 2

Not run (per brief).
