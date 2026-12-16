# UK Biobank RAP cost log protocol

**Scope:** How RAP compute spend is recorded for the planned mtDNA-versus-age analysis. Documents and a header-only CSV only. No RAP instance is launched from this file.

**Ground truth:** Repository rules come only from [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md). Cost ceilings, approved instance families, and budget owners are **not** in that checklist unless noted below. The companion estimate file `outputs/ukb_cost_estimate.md` was **missing** when this protocol was written; do not invent estimate numbers here.

## Open items

1. Restore or author `outputs/ukb_cost_estimate.md` and link its ceilings into this protocol — file absent at authorship.
2. Budget owner / who may approve instance types — `NOT IN CHECKLIST`.
3. Maximum allowed runtime or cost per query — `NOT IN CHECKLIST`.
4. Currency and billing account labels safe to commit — `NOT IN CHECKLIST` (avoid embedding DNAnexus project or org ids in log rows; checklist warns RAP outputs can contain DNAnexus ids).
5. Whether cost-log rows require AMS retention alongside push notes — checklist requires AMS Git Audit reports with submission notes; cost-log retention beyond the CSV `NOT IN CHECKLIST`.

---

## 1. Purpose

Keep a lightweight, non-participant log of RAP jobs so spend can be reviewed without exporting eid-keyed data. The log lives at `outputs/ukb_cost_log.csv` (header only until Stage 1/2 jobs run).

The cost log is **not** a substitute for:

- the UK Biobank data use agreement (checklist),
- pre-push privacy checks (checklist),
- or a missing cost estimate document.

---

## 2. Log file

**Path:** `outputs/ukb_cost_log.csv`

**Format:** CSV, UTF-8, header row required. One row per RAP job or billed query attempt that this project intends to track.

### 2.1 Columns

| Column | Meaning | Fill rule |
|--------|---------|-----------|
| `query_id` | Local opaque id for the job (for example `stage1-dict-001`). Not a DNAnexus `job-` / `file-` / `project-` id | Required. Do not paste platform ids that the checklist treats as sensitive RAP output residue |
| `date` | Calendar date the job ran (ISO `YYYY-MM-DD`) | Required |
| `purpose` | Short purpose string (for example `stage1 dictionary verify`, `stage2 mtdna_copy_number ~ age`) | Required. No eid or field-value payloads |
| `instance_type` | RAP / worker instance type string used | Required when known; else leave empty and note in purpose |
| `runtime` | Wall-clock runtime (recommend hours as a decimal, for example `1.5`) | Required when known |
| `cost` | Billed or estimated cost for that row | Required when known. Units `NOT IN CHECKLIST` until `outputs/ukb_cost_estimate.md` defines them |

Do not add columns that store participant counts tied to sparse cells, eid lists, `/mnt/project` paths, or DNAnexus ids.

### 2.2 Header-only bootstrap

On first commit the CSV contains only:

```text
query_id,date,purpose,instance_type,runtime,cost
```

No data rows until a real RAP job is authorised under Stage 1 or Stage 2 (not part of this documentation PR).

---

## 3. When to write a row

| Event | Log? |
|-------|------|
| Stage 1 dictionary / access checks that incur RAP compute | Yes, after the job finishes |
| Stage 2 analysis jobs | Yes, one row per billed job |
| Failed / aborted jobs that still incur cost | Yes; say `aborted` or `failed` in `purpose` |
| Pure documentation edits in this repository | No |
| Local synthetic / mock UKB runs outside RAP | No (not RAP spend) |

Recording a row does **not** authorise export of job stdout. Stdout remains under [UKB_RAP_ACCESS_PROTOCOL.md](UKB_RAP_ACCESS_PROTOCOL.md).

---

## 4. Checklist constraints that apply to the log

When the CSV or related notes are committed:

1. Review staged files individually; do not `git add -A`.
2. Ensure the log has no participant values, DNAnexus ids, or `/mnt/project` paths.
3. Run:

   ```bash
   uv run python -m rogen_aging.privacy.repo_policy tree --root .
   ./scripts/dev/ukbb_ci_compliance_audit.sh
   ```

4. Run the UK Biobank Git Audit Tool from AMS before push; keep the AMS report with submission notes.

Blocked extensions and allowlist rules in the checklist still apply to any companion artefacts; do not attach real extracts to justify a cost row.

---

## 5. Relation to the cost estimate

| Artefact | Role |
|----------|------|
| `outputs/ukb_cost_estimate.md` | Planned ceilings / assumptions — **missing at authorship** |
| `outputs/ukb_cost_log.csv` | Actual (or post-job estimated) per-query rows |
| This protocol | How to fill the log without violating the checklist |

Until the estimate file exists, do not invent budget caps in the log protocol. Compare future rows to the estimate only after that file is present.

Cost approval thresholds (who may spend how much) — `NOT IN CHECKLIST`.

---

## 6. Stages

| Stage | Cost-log action |
|-------|-----------------|
| Stage 0 (this PR) | Header-only CSV + this protocol |
| Stage 1 | Append rows for verification jobs — **do not run here** |
| Stage 2 | Append rows for analysis jobs — **do not run here** |

---

## 7. Related files

- [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md)
- [UKB_ANALYSIS_PROTOCOL.md](UKB_ANALYSIS_PROTOCOL.md)
- [UKB_RAP_ACCESS_PROTOCOL.md](UKB_RAP_ACCESS_PROTOCOL.md)
- `outputs/ukb_cost_log.csv`
- `outputs/ukb_cost_estimate.md` (expected input; absent at authorship)
