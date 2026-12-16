# Allele-direction status (overnight 2026-12-17)

**No allele directions were decided in this session.**

## Curation file (this worktree)

Source: `data/curation/longevity_allele_direction.csv`  
Command: `uv run python` + polars read.

| Metric | Value |
|--------|-------|
| Rows | 47 |
| Non-empty `longevity_associated_allele` | 0 |
| Non-empty `source_pmid` | 0 |

## Worklist (not re-written here)

T3 found an existing worklist on `origin/feature/allele-direction-worklist` (commits `5c00471` / `f329275`). Overnight rules: do not cherry-pick; do not write duplicate `outputs/allele_direction_worklist.csv` / builder script on this branch.

Counts copied from `git show origin/feature/allele-direction-worklist:outputs/allele_direction_status.json` (generated_at_utc `2026-12-16T21:32:49Z`, git_commit `5c00471a73268b23ceae07c681b4f6378eeb5b02`):

| Metric | Value |
|--------|-------|
| Worklist rows | 74 |
| Curation filled allele (before/after on that branch) | 0 / 0 |
| Curation filled pmid (before/after) | 0 / 0 |

Validator report on that branch (`outputs/allele_direction_validator_report.json`): `n_worklist_rows=74`, `n_ready_for_validator=0`; all 74 rows missing `studied_allele`, `direction`, `cohort`, `sample_size`, `pmid`, `page_or_table_reference`.

## PMID checks (PubMed esummary, this session)

PMIDs listed under `pmids_found_in_repo` in that status JSON were re-checked here via NCBI esummary (`retmode=json`). All four returned records (not UNVERIFIED):

| PMID | pmid_check (from esummary) |
|------|----------------------------|
| 20624856 | Kanao T 2010 Oct 1 Activation of FoxO by LRRK2 induces expression of proapoptotic proteins and alters survival of postmitotic dopaminergic neuron in Drosophila. |
| 21443682 | Slack C 2011 Oct dFOXO-independent effects of reduced insulin-like signaling in Drosophila. |
| 21518241 | Yamamoto R 2011 Aug Insulin receptor substrate chico acts with the transcription factor FOXO to extend Drosophila lifespan. |
| 31413261 | Deelen J 2019 Aug 14 A meta-analysis of genome-wide association studies identifies multiple longevity genes. |

Repo paths naming those PMIDs (from the other-branch status JSON): `analysis/FOXO1_longevity_analysis.md`, `docs/analysis/FOXO1_longevity_analysis.md`, `docs/gwas/README_deelen2019_GCST008598.txt`, `docs/gwas/README_deelen2019_GCST008599.txt`. None of those values were copied into `longevity_allele_direction.csv` (curation alleles/PMIDs remain empty).

## Rules observed

- Multi-allelic: never first ALT only (recorded on the other-branch builder; not re-run here).
- A/T and C/G: strand not resolved from letters.
- No paywalled text fetched.
