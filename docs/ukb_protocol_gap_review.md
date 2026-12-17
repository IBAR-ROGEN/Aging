# UKB protocol gap review

Sources (no checkout of the protocol branch):

- `git show 9833998:docs/UKB_ANALYSIS_PROTOCOL.md`
- `git show 9833998:docs/UKB_RAP_ACCESS_PROTOCOL.md`
- `git show 9833998:docs/UKB_COST_LOG_PROTOCOL.md`
- `git show 9833998:outputs/ukb_cost_log.csv` (header only)
- Current `docs/UKB_POLICY_CHECKLIST.md` on `overnight/2026-12-17`

Commit `9833998` message states analysis/access protocols take rules only from the
checklist, mark missing rules as `NOT IN CHECKLIST`, and leave every UKB field id
as `TO VERIFY`. Cost-log columns are **not** in the checklist.

## Checklist item → protocol coverage

| Checklist item | Covered section(s) or status |
|----------------|------------------------------|
| Repository has no UK Biobank participant-level data; synthetic fixtures are marked | Access §1 Principles; Access §3 Where data stay; Analysis §3.1 |
| Checklist does not replace the UK Biobank data use agreement | Access §1; Cost §1 Purpose |
| Before commit: review staged list (`git diff --cached --name-only`); open each file | Analysis §3.1; Cost §4 |
| Do not run `git add -A`; add files you read | Analysis §3.1; Cost §4 |
| Clear notebook outputs; `notebooks/05_ukb_exploration/` must have no saved outputs; other notebooks must not have text output that mentions UKB | Analysis §3.1; Access §4.2 |
| If a script ran on UKB-RAP, read outputs before commit (participant values, DNAnexus ids, `/mnt/project` paths) | Analysis §3.1; Access §1 / §3 / §4.2 |
| Run `uv run python -m rogen_aging.privacy.repo_policy tree --root .` (exit 0) | Access §5 (output checks); Analysis references checklist hygiene |
| Run `./scripts/dev/ukbb_ci_compliance_audit.sh` (exit 0) | Access §5; Cost §4; Analysis §3.1 points at checklist docs |
| Rules documented in UKB_PRE_COMMIT_HOOK.md and UKBB_CI_COMPLIANCE_AUDIT.md | Analysis §3.1 (points to checklist / those docs by reference via checklist) |
| Blocked extensions refused unless path listed in `config/sensitive_extension_allowlist.txt`; do not add a real extract to that list | Access §3 table; Access §4.2 |
| Run UK Biobank Git Audit Tool from AMS portal before push; tool not in repo | Access §1; Access §2 AMS row; Access §4.1 |
| Keep AMS report with submission notes; green local audit is not a substitute | Access §1; Access open item 4 (retention period `NOT IN CHECKLIST`) |

## Cost-log columns (explicitly NOT IN CHECKLIST)

From `9833998:docs/UKB_COST_LOG_PROTOCOL.md` §2.1 and header
`9833998:outputs/ukb_cost_log.csv`:

`query_id`, `date`, `purpose`, `instance_type`, `runtime`, `cost`

These columns are protocol/logging fields for RAP spend. They are **not**
checklist requirements. Units for `cost` are marked `NOT IN CHECKLIST` until
`outputs/ukb_cost_estimate.md` exists (missing at protocol authorship).

## Field ids

No numeric UKB field ids appear in the checklist. Protocol tables use only
`field id TO VERIFY in the RAP data dictionary` placeholders (commit `9833998`).
No field ids were invented in this review. No field id from another repo doc was
copied into this file.
