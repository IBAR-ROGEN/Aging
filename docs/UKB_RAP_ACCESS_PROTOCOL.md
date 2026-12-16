# UK Biobank RAP access protocol

**Scope:** Who may access which classes of material, where data remain, what may leave the platform, and how outputs are checked before export or repository commit. Documents only. No RAP query and no participant-level data handling is authorised by this file.

**Ground truth:** Enforceable rules are taken only from [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md). Roles, thresholds, and export numeric cutoffs that are absent from that checklist are marked `NOT IN CHECKLIST`. This file does not replace the UK Biobank data use agreement (stated in the checklist).

## Open items

1. Named project roles (PI, analysts, data manager, export reviewer) and their RAP project permissions — `NOT IN CHECKLIST`.
2. Small-cell suppression / minimum cell count for exportable tables — `NOT IN CHECKLIST`.
3. Formal RAP project id / DNAnexus project handle for this analysis — `NOT IN CHECKLIST` (and must not be committed if it is a live platform id; checklist warns RAP outputs can embed DNAnexus ids).
4. Who retains AMS Git Audit Tool reports and for how long — checklist requires keeping the AMS report with submission notes; retention period `NOT IN CHECKLIST`.
5. Dual-control export sign-off procedure — `NOT IN CHECKLIST`.
6. Missing `outputs/ukb_cost_estimate.md` at authorship; cost ceilings are not defined in the checklist.

---

## 1. Principles (from the checklist)

1. This repository has **no** UK Biobank participant-level data. Synthetic fixtures are marked and described elsewhere; they are not a substitute for RAP access controls.
2. The checklist **does not replace** the UK Biobank data use agreement.
3. RAP job outputs can contain participant values, DNAnexus ids, or `/mnt/project` paths. Those must be read and scrubbed before any commit.
4. Before push: local privacy/compliance checks must pass, and the UK Biobank Git Audit Tool must be run from the AMS portal. A green local audit is not a substitute for the AMS tool.

---

## 2. Who accesses what

The checklist does **not** name people, AMS accounts, or RAP permission tiers. Until those are added to an approved project record (outside inventing rules here):

| Access class | Who | What |
|--------------|-----|------|
| RAP project workspace | `NOT IN CHECKLIST` (authorised project members under the DUA only) | Participant-level UKB data and derived RAP tables **stay in RAP** |
| Aggregate export review | `NOT IN CHECKLIST` | Aggregate tables/figures proposed for export |
| GitHub / this repository | Anyone with repo access | Protocols, synthetic fixtures, scrubbed aggregate artefacts that passed checklist checks — **never** participant-level UKB data |
| AMS portal (Git Audit Tool) | Person performing the push (checklist: run it yourself) | Audit of material about to leave / be pushed; keep report with submission notes |

Do not invent role titles or named individuals in this protocol. Fill the `NOT IN CHECKLIST` cells only from a future checklist update or an external DUA/AMS record that is then cited without copying restricted identifiers into the repo.

---

## 3. Where data stay

| Material | Allowed location | Notes |
|----------|------------------|-------|
| Participant-level UKB phenotypes, genotypes, mtDNA calls, eid-keyed tables | Inside the UKB RAP project only | Checklist: repository has no participant-level UKB data |
| RAP logs, notebooks, job stdout that may contain eid, DNAnexus ids, or `/mnt/project` paths | Inside RAP until reviewed | Checklist: read outputs before committing |
| Synthetic fixtures | Repository paths documented for synthetic generators | Marked synthetic; not real UKB extracts |
| Aggregate analysis outputs after export approval | May leave RAP only after section 5 checks | Cell-size rule `NOT IN CHECKLIST` |
| Blocked binary/table extensions (real extracts) | Not in repository | Checklist: refused unless path is on `config/sensitive_extension_allowlist.txt`; **do not** add a real extract to that list |

---

## 4. What may leave the platform

### 4.1 May leave RAP (subject to section 5 and the DUA)

- Aggregate counts, model coefficients, confidence intervals, and fit diagnostics described in [UKB_ANALYSIS_PROTOCOL.md](UKB_ANALYSIS_PROTOCOL.md).
- Protocol documents and cost-log rows that contain **no** participant values, **no** DNAnexus ids, and **no** `/mnt/project` paths.
- AMS Git Audit reports retained with submission notes (checklist). Storage location outside RAP is `NOT IN CHECKLIST`; do not commit participant-bearing audit attachments.

### 4.2 Must not leave RAP into this repository

Per checklist:

- Participant-level values
- DNAnexus ids embedded in logs or tables
- `/mnt/project` paths
- Saved notebook outputs under `notebooks/05_ukb_exploration/`
- Notebook text outputs that mention UKB (any notebook)
- Real UKB extracts under blocked extensions, including by allowlisting them

Anything else the DUA restricts remains restricted even if absent from the checklist wording.

---

## 5. Output checks before export

Perform these in order for any artefact that will leave RAP or enter git.

### 5.1 Inside RAP (pre-export)

1. Confirm the artefact is aggregate-only (no eid column, no per-participant rows).
2. Small-cell / minimum cell count — `NOT IN CHECKLIST`. Until a checklist or DUA-backed numeric rule is recorded, do not export sparse crosstabs; prefer model-level aggregates and large-N descriptive summaries.
3. Search the artefact and accompanying logs for DNAnexus ids and `/mnt/project` strings; remove or rewrite before export.
4. Record the export intent in the cost / analysis notes (see [UKB_COST_LOG_PROTOCOL.md](UKB_COST_LOG_PROTOCOL.md) for compute logging). Export approver identity — `NOT IN CHECKLIST`.

### 5.2 Before commit to this repository (checklist)

1. Review the staged list: `git diff --cached --name-only`. Open each file. Do **not** run `git add -A`. Add only files that were read.
2. Clear notebook outputs. Ensure `notebooks/05_ukb_exploration/` has no saved outputs. Ensure no other notebook has text output that mentions UKB.
3. If the files came from a UKB-RAP script, re-read them for participant values, DNAnexus ids, and `/mnt/project` paths.
4. Run from the repo root (both must exit 0):

   ```bash
   uv run python -m rogen_aging.privacy.repo_policy tree --root .
   ./scripts/dev/ukbb_ci_compliance_audit.sh
   ```

5. Run the UK Biobank Git Audit Tool from the AMS portal. Keep the AMS report with submission notes. Do not treat a green local audit as sufficient alone.

### 5.3 After failed checks

- Do not push.
- Do not widen `config/sensitive_extension_allowlist.txt` to admit a real extract.
- Fix or drop the offending files; re-run section 5.2 from the top.

---

## 6. Relation to analysis stages

| Stage | Access implication |
|-------|--------------------|
| Stage 0 (this PR) | Documents and header-only cost log only |
| Stage 1 | Dictionary / access verification inside RAP — **not run from this document** |
| Stage 2 | Analysis jobs inside RAP — **not run from this document** |

This protocol does not state that any UKB field exists or is accessible.

---

## 7. Related files

- [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md)
- [UKB_ANALYSIS_PROTOCOL.md](UKB_ANALYSIS_PROTOCOL.md)
- [UKB_COST_LOG_PROTOCOL.md](UKB_COST_LOG_PROTOCOL.md)
- [UKB_PRE_COMMIT_HOOK.md](UKB_PRE_COMMIT_HOOK.md) and [UKBB_CI_COMPLIANCE_AUDIT.md](UKBB_CI_COMPLIANCE_AUDIT.md) — implementation detail for the checklist commands (rules used for enforcement in this access protocol remain those stated in the checklist)
