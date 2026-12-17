# Test command consistency (docs vs `ci.yml`)

Compared pytest commands that **list test file paths** in `*.md` and
`.github/workflows/*` against the matrix in `.github/workflows/ci.yml` (job
`test`, suites `integrative` / `ukb` / `clock` / `core`).
Recorded on `overnight/2026-12-17`.

## CI matrix paths (source of truth)

From `.github/workflows/ci.yml`:

| Suite | Paths |
|-------|-------|
| integrative | `tests/test_integrative.py` |
| ukb | `tests/test_ukb_integration.py`, `tests/test_ukb_mock_gen.py`, `tests/test_mock_clinical_csv.py`, `tests/test_synthetic_vcf.py`, `tests/test_ukbb_ci_compliance_audit.py` |
| clock | `tests/test_clock_regression.py`, `tests/test_evaluate_methylation_clock.py`, `tests/test_validate_methylation_matrix.py` |
| core | `tests/test_package_imports.py`, `tests/test_root_shims.py`, `tests/test_ensembl_client.py`, `tests/test_config.py`, `tests/test_af_comparison_summary.py`, `tests/test_overlap_enrichment.py` |

CI sync: `uv sync --frozen --extra dev` (no `--extra seq`).
Runner: `ubuntu-latest`. Project `requires-python = ">=3.12"`; setup-uv selects
interpreter from the project (no explicit `python-version:` key in `ci.yml`).

## Docs that list paths (mismatch notes)

| Doc | Command / claim | Match to CI matrix? |
|-----|-----------------|---------------------|
| `docs/INTEGRATIVE_PIPELINE.md` | `pytest tests/test_integrative.py tests/test_integrated_evidence.py` | **Partial** — `test_integrated_evidence.py` is **not** in CI matrix |
| `docs/CLOCK_LIBRARY.md` | lists clock tests **plus** `test_audit_clock_artifacts.py` and `test_package_imports.py` | **Partial** — audit + package_imports not in CI `clock` suite (package_imports is in `core`) |
| `docs/METHYLATION_CLOCK_VALIDATION.md` | `test_evaluate_methylation_clock.py`; separately `test_audit_clock_artifacts.py` | evaluate: in CI clock; audit: **not** in CI matrix |
| `docs/UKB_INTEGRATION_PIPELINE.md` | `tests/test_ukb_integration.py` | yes (subset of ukb suite) |
| `docs/SYNTHETIC_UKB_GENERATOR.md` | `tests/test_mock_clinical_csv.py` | yes (subset) |
| `docs/SYNTHETIC_UKB_RAP_GENERATOR.md` | `tests/test_ukb_mock_gen.py` | yes (subset) |
| `docs/SYNTHETIC_ROMANIAN_VCF_GENERATOR.md` | `tests/test_synthetic_vcf.py` | yes (subset) |
| `docs/GENOMICS_ANALYSIS.md` | `tests/test_eqtl_coverage.py` | **not** in CI matrix |
| Overnight docs (`eqtl_smoke_test.md`, `eqtl_client_comparison.md`, `pool_bedmethyl_comparison.md`, `local_edits_report.md`, …) | list overnight-local commands | **not CI claims**; paths are outside matrix by design |
| `docs/UKBB_CI_COMPLIANCE_AUDIT.md` | says run full `uv run pytest -q` before audit | CI `compliance-audit` job does **not** run pytest; full suite is a local/docs recommendation |
| `docs/GSE40279_CLOCK_TRAINING.md` | “CI runs `uv run pytest -q`” | **oversimplified** — CI runs the path matrix, not bare full-suite `pytest -q` |
| `docs/PROJECT_STRUCTURE.md` | describes matrix including config + methylation-matrix preflight | broadly aligned (`test_config` in core; `test_validate_methylation_matrix` in clock) |

## Fixes applied (branch-created files only)

- `docs/pr12_description_draft.md`: corrected open-item text that implied a
  historical “3 skipped” baseline; U5 measured **5** skips at both HEAD and
  `a90cae9` (same five reasons).

Pre-existing docs with mismatches above were **not** edited (not created on
this branch).
