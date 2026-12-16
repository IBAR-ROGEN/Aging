# Branch status relative to `docs/ukb-policy-alignment`

Inventory of local branches that are not fully merged into the current working
branch. Generated for PR preparation; no merges were performed.

Current branch: `docs/ukb-policy-alignment` (tracks `origin/docs/ukb-policy-alignment`).
Base for the open PR: `main`.

Open PR: https://github.com/IBAR-ROGEN/Aging/pull/12

## Summary

| Branch | Status vs current | Content conflicts |
|---|---|---|
| `backup-before-rewrite` | contained | — |
| `backup/fork-main-15` | no merge-base | — |
| `chore/repo-public-hygiene` | contained | — |
| `chore/ruff-unify-tooling` | unmerged | yes (merge-tree) |
| `chore/sept-followup-to-main` | unmerged | none detected |
| `feature/july-clock-console-entries` | unmerged | yes (merge-tree) |
| `feature/sept-secure-pipeline` | contained | — |
| `feature/synthetic-methylation-preflight` | contained | — |
| `fix/ci-omitted-tests-mypy` | unmerged | yes (merge-tree) |
| `fix/ensembl-clock-eval-dedup` | unmerged | yes (merge-tree) |
| `main` | ancestor / behind tip of current | — |
| `merge/upstream-into-fork` | unmerged | overlapping paths (no markers) |


### `backup-before-rewrite`
- status: fully contained in `docs/ukb-policy-alignment` (merged / ancestor)
- ahead/behind vs current: 0/118

### `backup/fork-main-15`
- status: no merge-base with `docs/ukb-policy-alignment` (unrelated histories or missing objects)

### `chore/repo-public-hygiene`
- status: fully contained in `docs/ukb-policy-alignment` (merged / ancestor)
- ahead/behind vs current: 0/60

### `chore/ruff-unify-tooling`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 1 / 62
- files touched vs `docs/ukb-policy-alignment...chore/ruff-unify-tooling` (67):
  - `.flake8`
  - `.github/workflows/ci.yml`
  - `.pre-commit-config.yaml`
  - `README.md`
  - `docs/CONTRIBUTING.md`
  - `docs/UKB_PRE_COMMIT_HOOK.md`
  - `pyproject.toml`
  - `scripts/alphagenome/alphagenome_sequence_comparer.py`
  - `scripts/alphagenome/analyze_alphagenome_results.py`
  - `scripts/alphagenome/visualize_alphagenome_results.py`
  - `scripts/alphagenome_sequence_comparer.py`
  - `scripts/analyze_alphagenome_results.py`
  - `scripts/clock/train_clock_on_gse40279.py`
  - `scripts/clock/validate_clock.py`
  - `scripts/compare_af_gnomad.py`
  - `scripts/dev/install_pre_commit_hook.sh`
  - `scripts/dev/methylation-clocks.py`
  - `scripts/dev/search_aging_ngs_datasets.py`
  - `scripts/dev/security_check.sh`
  - `scripts/eda_mock_integration.py`
  - `scripts/figures/generate_agent_system_schema.py`
  - `scripts/figures/generate_agent_system_schema_fallback.py`
  - `scripts/figures/generate_bimodal_heatmap.py`
  - `scripts/figures/generate_network_fig.py`
  - `scripts/figures/generate_pipeline_diagram.py`
  - `scripts/figures/plot_af_comparison.py`
  - `scripts/figures/plot_clock_eval.py`
  - `scripts/figures/plot_consequence_summary.py`
  - `scripts/figures/reconcile_and_generate_figures.py`
  - `scripts/figures/render_dashboard_figure_mockup.py`
  - `scripts/figures/render_figure1c_mechanisms_network.py`
  - `scripts/figures/render_longevity_network_diagram.py`
  - `scripts/generate_agent_system_schema.py`
  - `scripts/generate_agent_system_schema_fallback.py`
  - `scripts/generate_bimodal_heatmap.py`
  - `scripts/generate_clock_validation.py`
  - `scripts/generate_la_snp_per_gene_plot.py`
  - `scripts/generate_methylation_visualizations.py`
  - `scripts/generate_network_fig.py`
  - `scripts/generate_pipeline_diagram.py`
  - `scripts/mock_ukb_generator.py`
  - `scripts/render_dashboard_figure_mockup.py`
  - `scripts/render_figure1c_mechanisms_network.py`
  - `scripts/render_longevity_network_diagram.py`
  - `scripts/run_clock.py`
  - `scripts/run_integration.py`
  - `scripts/ukb/run_july_annotation_pipeline.py`
  - `scripts/ukb_la_snp_lookup.py`
  - `scripts/ukb_mock_gen.py`
  - `scripts/validate_clock.py`
  - `scripts/visualize_alphagenome_results.py`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/clock/evaluate.py`
  - `src/rogen_aging/eda_dashboard/app.py`
  - `src/rogen_aging/eda_dashboard/data.py`
  - `src/rogen_aging/eda_dashboard/sidebar.py`
  - `src/rogen_aging/eda_dashboard/tabs.py`
  - `src/rogen_aging/ensembl/client.py`
  - `src/rogen_aging/ensembl/variants.py`
  - `src/rogen_aging/integrative/io.py`
  - `src/rogen_aging/integrative/variant_tissue_mapper.py`
  - `src/rogen_aging/network_visualizer.py`
  - `tests/test_ensembl_client.py`
  - `tests/test_evaluate_methylation_clock.py`
  - `tests/test_integrative.py`
  - `tests/test_ukb_integration.py`
  - `uv.lock`
- merge-tree content conflicts with `docs/ukb-policy-alignment` (10):
  - `.github/workflows/ci.yml`
  - `README.md`
  - `docs/CONTRIBUTING.md`
  - `docs/UKB_PRE_COMMIT_HOOK.md`
  - `pyproject.toml`
  - `scripts/dev/security_check.sh`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/clock/evaluate.py`
  - `src/rogen_aging/ensembl/client.py`
  - `uv.lock`

### `chore/sept-followup-to-main`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 1 / 6
- files touched vs `docs/ukb-policy-alignment...chore/sept-followup-to-main` (3):
  - `data/external/eqtl_QTS000002_index.html`
  - `data/external/eqtl_sumstats_index.html`
  - `scripts/clock/pool_wf_mods_bedmethyl.py`
- conflicts with `docs/ukb-policy-alignment`: none detected

### `feature/july-clock-console-entries`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 1 / 62
- files touched vs `docs/ukb-policy-alignment...feature/july-clock-console-entries` (26):
  - `INPUT_MANIFEST.md`
  - `README.md`
  - `docs/ACTIVITIES.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/CODE_MODULES_REFERENCE.md`
  - `docs/FIGURES.md`
  - `docs/GENOMICS_ANALYSIS.md`
  - `docs/JULY_ANNOTATION_PIPELINE.md`
  - `docs/METHYLATION_CLOCK_VALIDATION.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/WORKFLOWS.md`
  - `pyproject.toml`
  - `scripts/clock/evaluate_methylation_clock.py`
  - `scripts/dev/write_pipeline_fixtures.py`
  - `scripts/ukb/run_july_annotation_pipeline.py`
  - `src/rogen_aging/annotation/__init__.py`
  - `src/rogen_aging/annotation/july.py`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/cli/july_annotate.py`
  - `src/rogen_aging/clock/gse87571.py`
  - `src/rogen_aging/integrative/io.py`
  - `src/rogen_aging/integrative/variant_tissue_mapper.py`
  - `src/rogen_aging/pipeline_fixtures.py`
  - `tests/test_evaluate_methylation_clock.py`
  - `tests/test_package_imports.py`
  - `tests/test_root_shims.py`
- merge-tree content conflicts with `docs/ukb-policy-alignment` (14):
  - `INPUT_MANIFEST.md`
  - `README.md`
  - `docs/ACTIVITIES.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/CODE_MODULES_REFERENCE.md`
  - `docs/GENOMICS_ANALYSIS.md`
  - `docs/JULY_ANNOTATION_PIPELINE.md`
  - `docs/METHYLATION_CLOCK_VALIDATION.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/WORKFLOWS.md`
  - `pyproject.toml`
  - `scripts/clock/evaluate_methylation_clock.py`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/pipeline_fixtures.py`

### `feature/sept-secure-pipeline`
- status: fully contained in `docs/ukb-policy-alignment` (merged / ancestor)
- ahead/behind vs current: 0/30

### `feature/synthetic-methylation-preflight`
- status: fully contained in `docs/ukb-policy-alignment` (merged / ancestor)
- ahead/behind vs current: 0/59

### `fix/ci-omitted-tests-mypy`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 1 / 62
- files touched vs `docs/ukb-policy-alignment...fix/ci-omitted-tests-mypy` (7):
  - `.github/workflows/ci.yml`
  - `README.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/UKB_PRE_COMMIT_HOOK.md`
  - `docs/WORKFLOWS.md`
  - `scripts/dev/security_check.sh`
- merge-tree content conflicts with `docs/ukb-policy-alignment` (7):
  - `.github/workflows/ci.yml`
  - `README.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/UKB_PRE_COMMIT_HOOK.md`
  - `docs/WORKFLOWS.md`
  - `scripts/dev/security_check.sh`

### `fix/ensembl-clock-eval-dedup`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 2 / 62
- files touched vs `docs/ukb-policy-alignment...fix/ensembl-clock-eval-dedup` (34):
  - `INPUT_MANIFEST.md`
  - `README.md`
  - `docs/ACTIVITIES.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/CODE_MODULES_REFERENCE.md`
  - `docs/FIGURES.md`
  - `docs/GENOMICS_ANALYSIS.md`
  - `docs/JULY_ANNOTATION_PIPELINE.md`
  - `docs/LA_SNP_VEP_ANNOTATION.md`
  - `docs/METHYLATION_CLOCK_VALIDATION.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/WORKFLOWS.md`
  - `pyproject.toml`
  - `scripts/clock/evaluate_methylation_clock.py`
  - `scripts/dev/write_pipeline_fixtures.py`
  - `scripts/ukb/annotate_la_snps_vep.py`
  - `scripts/ukb/run_july_annotation_pipeline.py`
  - `src/rogen_aging/annotation/__init__.py`
  - `src/rogen_aging/annotation/july.py`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/cli/july_annotate.py`
  - `src/rogen_aging/clock/__init__.py`
  - `src/rogen_aging/clock/evaluate.py`
  - `src/rogen_aging/clock/gse87571.py`
  - `src/rogen_aging/ensembl/__init__.py`
  - `src/rogen_aging/ensembl/client.py`
  - `src/rogen_aging/ensembl/vep.py`
  - `src/rogen_aging/integrative/io.py`
  - `src/rogen_aging/integrative/variant_tissue_mapper.py`
  - `src/rogen_aging/pipeline_fixtures.py`
  - `tests/test_ensembl_client.py`
  - `tests/test_evaluate_methylation_clock.py`
  - `tests/test_package_imports.py`
  - `tests/test_root_shims.py`
- merge-tree content conflicts with `docs/ukb-policy-alignment` (16):
  - `INPUT_MANIFEST.md`
  - `README.md`
  - `docs/ACTIVITIES.md`
  - `docs/CLOCK_LIBRARY.md`
  - `docs/CODE_MODULES_REFERENCE.md`
  - `docs/GENOMICS_ANALYSIS.md`
  - `docs/JULY_ANNOTATION_PIPELINE.md`
  - `docs/METHYLATION_CLOCK_VALIDATION.md`
  - `docs/PROJECT_STRUCTURE.md`
  - `docs/WORKFLOWS.md`
  - `pyproject.toml`
  - `scripts/clock/evaluate_methylation_clock.py`
  - `src/rogen_aging/cli/clock.py`
  - `src/rogen_aging/clock/evaluate.py`
  - `src/rogen_aging/ensembl/client.py`
  - `src/rogen_aging/pipeline_fixtures.py`

### `main`
- status: fully contained in `docs/ukb-policy-alignment` (merged / ancestor)
- ahead/behind vs current: 0/62

### `merge/upstream-into-fork`
- status: unmerged into `docs/ukb-policy-alignment`
- commits only on branch / only on current: 16 / 103
- files touched vs `docs/ukb-policy-alignment...merge/upstream-into-fork` (14):
  - `.local/graphviz/graphviz.tar.gz`
  - `METHYLATION_PIPELINE_README.md`
  - `Network_Analysis_Nov.png`
  - `analysis/Bioinformatics_Pipeline_Diagram`
  - `analysis/FOXO1_longevity_analysis.md`
  - `analysis/Fig4_Agent_System_Schema`
  - `analysis/Longevity_Direction_of_Effect_Analysis.md`
  - `analysis/ROGEN_Methylation_Pipeline_Summary.md`
  - `analysis/aging_related_datasets/search_aging_ngs_datasets.py`
  - `analysis/methylation/methylation-clocks.py`
  - `downstream_analysis.R`
  - `notebooks/analysis/Clock_Validation_Nov.png`
  - `notebooks/analysis/Variant_Annotation_Pie.png`
  - `scripts/install_graphviz.sh`
- no merge-tree conflict markers; overlapping edited paths (12):
  - `.local/graphviz/graphviz.tar.gz`
  - `analysis/Bioinformatics_Pipeline_Diagram`
  - `analysis/FOXO1_longevity_analysis.md`
  - `analysis/Fig4_Agent_System_Schema`
  - `analysis/Longevity_Direction_of_Effect_Analysis.md`
  - `analysis/ROGEN_Methylation_Pipeline_Summary.md`
  - `analysis/aging_related_datasets/search_aging_ngs_datasets.py`
  - `analysis/methylation/methylation-clocks.py`
  - `downstream_analysis.R`
  - `notebooks/analysis/Clock_Validation_Nov.png`
  - `notebooks/analysis/Variant_Annotation_Pie.png`
  - `scripts/install_graphviz.sh`

## Notes

- Contained branches need no further merge into `docs/ukb-policy-alignment`.
- `backup/fork-main-15` has no merge-base with this checkout lineage; treat as
  a fork snapshot, not a merge candidate.
- Unmerged feature/fix branches that conflict on docs (`INPUT_MANIFEST.md`,
  `README.md`, `docs/*`) and shared package modules (`cli/clock.py`,
  `clock/evaluate.py`, `ensembl/client.py`) should be rebased or merged one at
  a time after this PR lands on `main`.
- This document does not authorize merging any of the listed branches.

