# UK Biobank RAP analysis protocol

**Scope:** Documents-only protocol for a planned RAP analysis. This file does not assert that any UK Biobank field exists, is accessible, or has been checked. Stage 1 (dictionary / access verification) and Stage 2 (analysis) are out of scope here and must not be run from this document.

**Ground truth:** Rules and thresholds that govern repository behaviour are taken only from [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md). Anything not stated there is marked `NOT IN CHECKLIST`. Field identifiers are never invented; each variable is written as `<name>: field id TO VERIFY in the RAP data dictionary`.

## Open items

1. Confirm every named phenotype / sequencing-derived variable against the RAP data dictionary (Stage 1). No field id is filled in this protocol.
2. Confirm whether mtDNA copy number and heteroplasmy burden are released UKB fields, derived RAP products, or must be computed inside RAP from permitted inputs — `NOT IN CHECKLIST`; Stage 1 decides.
3. Small-cell / minimum cell-count suppression threshold for tabulated or model outputs — `NOT IN CHECKLIST`.
4. Exact covariate coding (for example sex coding, assessment centre levels) — `NOT IN CHECKLIST`; Stage 1 dictionary check required.
5. Approved model specification (link function, robust SEs, multiple-testing rule) beyond the outline below — `NOT IN CHECKLIST`.
6. Missing input `outputs/ukb_cost_estimate.md` at protocol authorship time; cost ceilings are recorded under the cost-log protocol, not here.

---

## 1. Research question

Among UK Biobank participants with usable mitochondrial measures available inside RAP:

1. How does **mtDNA copy number** associate with chronological age?
2. How does **heteroplasmy burden** associate with chronological age?

Both associations are estimated with the same covariate adjustment. Inference and reporting are limited to **aggregate** summaries (coefficients, confidence intervals, fit diagnostics, and cell counts that pass export checks). No participant-level rows leave RAP except as required by the access protocol and the checklist rules for repository commits.

This protocol does **not** claim that the required fields or derived measures exist or are accessible. Stage 1 must verify that before any job is submitted.

---

## 2. Variables needed

Every UK Biobank field id below is a placeholder. Replace each `TO VERIFY` entry only after a RAP data-dictionary check (Stage 1). Do not paste numeric field ids from memory into this file.

### 2.1 Outcomes / exposures of interest

| Role | Variable name | Field id |
|------|---------------|----------|
| Exposure / phenotype | chronological age at assessment | `chronological_age`: field id TO VERIFY in the RAP data dictionary |
| Outcome | mtDNA copy number | `mtdna_copy_number`: field id TO VERIFY in the RAP data dictionary |
| Outcome | heteroplasmy burden | `heteroplasmy_burden`: field id TO VERIFY in the RAP data dictionary |

If Stage 1 finds that `mtdna_copy_number` or `heteroplasmy_burden` are not released columns, they may only be produced inside RAP from inputs that Stage 1 confirms are permitted. Derivation recipes are **not** specified here (Stage 2). Quality gates for any such derivation must be written only after Stage 1 confirms the input fields.

### 2.2 Participant key and analysis filters

| Role | Variable name | Field id |
|------|---------------|----------|
| Join key (RAP-internal only) | participant eid | `eid`: field id TO VERIFY in the RAP data dictionary |
| Inclusion / withdrawal | genetic sex or recorded sex (as required for QC) | `sex`: field id TO VERIFY in the RAP data dictionary |
| Inclusion | genetically inferred ancestry or self-reported ethnic background (analysis-set definition TBD in Stage 1) | `ancestry_or_ethnic_background`: field id TO VERIFY in the RAP data dictionary |
| Optional filter | assessment centre | `assessment_centre`: field id TO VERIFY in the RAP data dictionary |
| Optional filter | blood draw / sample measurement batch if released for the mtDNA assay | `mtdna_assay_batch`: field id TO VERIFY in the RAP data dictionary |

### 2.3 Covariates (planned adjustment set)

Adjust both age associations for the following, subject to Stage 1 dictionary confirmation. If a covariate is unavailable, drop it and record that in the Stage 1 note — do not substitute an unverified field id.

| Covariate | Variable name | Field id |
|-----------|---------------|----------|
| Sex | `sex` | `sex`: field id TO VERIFY in the RAP data dictionary |
| Assessment centre | `assessment_centre` | `assessment_centre`: field id TO VERIFY in the RAP data dictionary |
| Smoking status (if used) | `smoking_status` | `smoking_status`: field id TO VERIFY in the RAP data dictionary |
| Body mass index (if used) | `bmi` | `bmi`: field id TO VERIFY in the RAP data dictionary |
| White blood cell / blood cell composition (if used for blood-based mtDNA) | `blood_cell_composition` | `blood_cell_composition`: field id TO VERIFY in the RAP data dictionary |

Any additional covariate is `NOT IN CHECKLIST` until named in a Stage 1 dictionary note and added to this table with the same `TO VERIFY` wording until verified.

---

## 3. Quality criteria

Repository and export hygiene follows [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md). Analysis QC below is protocol intent only; numeric QC cutoffs that are not in the checklist are marked accordingly.

### 3.1 From the checklist (must follow)

- This repository must not hold UK Biobank participant-level data.
- Before any commit of RAP-related artefacts: review the staged file list (`git diff --cached --name-only`); do not use `git add -A`; add only files that were read.
- Clear notebook outputs. `notebooks/05_ukb_exploration/` must have no saved outputs. Any other notebook must not have text output that mentions UKB.
- If a script ran on UKB-RAP, read its outputs before committing them. RAP jobs can write participant values, DNAnexus ids, or `/mnt/project` paths into logs, notebooks, and tables.
- Local checks before push (both must exit 0):

  ```bash
  uv run python -m rogen_aging.privacy.repo_policy tree --root .
  ./scripts/dev/ukbb_ci_compliance_audit.sh
  ```

- Blocked extensions are refused unless the path is listed in `config/sensitive_extension_allowlist.txt`. Do not add a real extract to that list.
- Run the UK Biobank Git Audit Tool from the AMS portal before push. Keep the AMS report with submission notes. A green local audit is not a substitute.

### 3.2 Analysis QC (not stated in the checklist)

| Criterion | Status |
|-----------|--------|
| Minimum depth / VAF / coverage for derived mtDNA measures | `NOT IN CHECKLIST` (local public-validation defaults in `config/mtdna_calling.yaml` are **not** UKB RAP QC rules and must not be copied here as UKB thresholds) |
| Small-cell suppression / minimum cell count for tables | `NOT IN CHECKLIST` |
| Maximum missingness per covariate | `NOT IN CHECKLIST` |
| Relatedness / kinship exclusion rule | `NOT IN CHECKLIST` |
| Withdrawal / consent filter implementation | `NOT IN CHECKLIST` beyond “no participant-level data in the repository” |

Until Stage 1 and project DUA procedures fill the `NOT IN CHECKLIST` rows, no tabulated cell that could identify participants may be exported. Prefer counts and model summaries that remain aggregate.

---

## 4. Model

Two parallel models (same covariates; one outcome each):

1. `mtdna_copy_number ~ chronological_age + covariates`
2. `heteroplasmy_burden ~ chronological_age + covariates`

**Link / family:** `NOT IN CHECKLIST` (choose in Stage 2 after Stage 1 confirms outcome distributions; do not hard-code here).

**Primary coefficient of interest:** association of `chronological_age` with each mitochondrial outcome, holding the planned covariates fixed.

**Population / analysis set:** `NOT IN CHECKLIST` (define after Stage 1 confirms filters and sample sizes).

**Multiple testing:** `NOT IN CHECKLIST` (at minimum report both models; formal FWER/FDR rule TBD).

Do not fit or export participant-level residuals, BLUPs, or per-eid predictions outside RAP.

---

## 5. Outputs (aggregate only)

Permitted output *classes* for later export review (access protocol). Nothing below is a claim that data were produced.

| Output | Content | Granularity |
|--------|---------|-------------|
| Analysis N | Total N and N by analysis set after QC | Aggregate count |
| Descriptive table | Mean / SD or median / IQR of age and mitochondrial outcomes; covariate category percentages | Aggregate only |
| Model table | Coefficient, SE or CI, p-value for age and covariates | Aggregate only |
| Fit diagnostics | R² / deviance / convergence flags as applicable | Aggregate only |
| Exclusion flowchart counts | N excluded per QC reason | Aggregate counts; cell-size rule `NOT IN CHECKLIST` |

### 5.1 Prohibited in this repository (checklist)

- Participant-level rows, eid lists, or per-participant mitochondrial calls
- DNAnexus ids or `/mnt/project` paths in committed logs, notebooks, or tables
- Saved outputs under `notebooks/05_ukb_exploration/`
- Notebook text outputs that mention UKB
- Real UKB extracts under blocked extensions, including via `config/sensitive_extension_allowlist.txt`

### 5.2 Export path

Any aggregate file intended to leave RAP must pass the pre-export checks in [UKB_RAP_ACCESS_PROTOCOL.md](UKB_RAP_ACCESS_PROTOCOL.md) and, before a repository push, the checklist commands and AMS Git Audit Tool above.

---

## 6. Stages (explicit non-execution)

| Stage | Purpose | This document |
|-------|---------|---------------|
| Stage 0 | Protocols and cost log (this PR) | In scope |
| Stage 1 | Dictionary / access verification | **Do not run here** |
| Stage 2 | RAP analysis jobs | **Do not run here** |

---

## 7. Related files

- [UKB_POLICY_CHECKLIST.md](UKB_POLICY_CHECKLIST.md) — only source of enforceable repo rules used here
- [UKB_RAP_ACCESS_PROTOCOL.md](UKB_RAP_ACCESS_PROTOCOL.md) — who accesses what; export checks
- [UKB_COST_LOG_PROTOCOL.md](UKB_COST_LOG_PROTOCOL.md) — how RAP spend is logged
- `outputs/ukb_cost_log.csv` — header-only cost log
- `outputs/ukb_cost_estimate.md` — **missing at authorship**; reopen cost planning when present
