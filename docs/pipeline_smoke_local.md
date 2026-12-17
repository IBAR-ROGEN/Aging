# Pipeline-smoke steps run locally (no GitHub services)

Mirrors `.github/workflows/ci.yml` job `pipeline-smoke` / `generate-fixtures`
steps that do not need Actions artifacts upload/download.
Worktree: `/Users/mityatoren/code/rogen-overnight` @ overnight branch.
Generated paths are gitignored; **not committed** (R6).

## Steps run

| Step | Command | Exit | Notes |
|------|---------|------|-------|
| Write fixtures | `uv run python scripts/dev/write_pipeline_fixtures.py` | 0 | Wrote paths listed by script under `data/`, `analysis/integrative/fixtures/`, `models/fixtures/` |
| July demo | `uv run python scripts/ukb/run_july_annotation_pipeline.py --demo` | 0 | Wrote `outputs/demo/Supplementary_Table_1_Annotated_Variants.xlsx` (11487 bytes); variants=8 |
| Copy workbook | `cp outputs/demo/Supplementary_Table_1_Annotated_Variants.xlsx outputs/Supplementary_Table_1_Annotated_Variants.xlsx` | 0 | Same as CI smoke |
| Integrative regen | `uv run python scripts/integrative/run_pipeline.py` | 0 | variants=8 |

## Fixture verification (CI `Verify fixture artefacts` list)

| Path | Present | Size (bytes) |
|------|---------|--------------|
| `data/processed/prioritized_variants.csv` | yes | 285 |
| `data/scores/alphagenome_raw.parquet` | yes | 2630 |
| `data/scores/alphamissense_raw.parquet` | yes | 1393 |
| `analysis/integrative/fixtures/annotated_variants.parquet` | yes | 3570 |
| `analysis/integrative/fixtures/eqtls.parquet` | yes | 2243 |
| `models/fixtures/fixture_clock_cg_test.pkl` | yes | 13978 |

## Regenerated integrative results (CI smoke tests)

| Path | Present | Size (bytes) |
|------|---------|--------------|
| `analysis/integrative/results/annotated_variants.parquet` | yes | 12733 |
| `analysis/integrative/results/eqtl_summary.parquet` | yes | 3562 |
| `analysis/integrative/results/variant_risks.parquet` | yes | 15014 |

## Not run locally

- `actions/upload-artifact` / `actions/download-artifact` (GitHub services)
- Full CI job orchestration

## Ignore / commit check

`git check-ignore` confirmed fixture CSV, demo xlsx, and
`analysis/integrative/results/` are ignored. No generated data staged.
