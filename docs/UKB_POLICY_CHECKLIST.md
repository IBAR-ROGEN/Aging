# UK Biobank pre-push checklist

Use this before `git push`. It does not replace the UK Biobank data use agreement.

This repository has no UK Biobank participant-level data. Synthetic fixtures are marked and are described in [SYNTHETIC_UKB_RAP_GENERATOR.md](SYNTHETIC_UKB_RAP_GENERATOR.md) and [SYNTHETIC_UKB_GENERATOR.md](SYNTHETIC_UKB_GENERATOR.md).

## Before you commit

1. Review the staged list. Run `git diff --cached --name-only` and open each file.
2. Do not run `git add -A`. Add the files you read.
3. Clear notebook outputs. `notebooks/05_ukb_exploration/` must have no saved outputs. Any other notebook must not have text output that mentions UKB.
4. If a script ran on UKB-RAP, read its outputs before you commit them. RAP jobs can write participant values, DNAnexus ids, or `/mnt/project` paths into logs, notebooks, and tables.

## Checks to run

From the repo root:

```bash
uv run python -m rogen_aging.privacy.repo_policy tree --root .
./scripts/dev/ukbb_ci_compliance_audit.sh
```

Both must exit 0. The rules are in [UKB_PRE_COMMIT_HOOK.md](UKB_PRE_COMMIT_HOOK.md) and [UKBB_CI_COMPLIANCE_AUDIT.md](UKBB_CI_COMPLIANCE_AUDIT.md).

Blocked extensions are refused unless the path is listed in `config/sensitive_extension_allowlist.txt`. Do not add a real extract to that list.

## UK Biobank Git Audit Tool

Run the UK Biobank Git Audit Tool yourself from the AMS portal before you push. It is not in this repository, and it cannot be run from here.

Keep the AMS report with your submission notes. A green local audit is not a substitute for that tool.
