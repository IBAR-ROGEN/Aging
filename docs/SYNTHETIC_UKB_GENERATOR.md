# Synthetic UK Biobank Data Generator

**Project:** IBAR-ROGEN Aging  
**CLI:** `uv run rogen-ukb-mock-clinical`  
**Script:** `scripts/ukb/mock_clinical_csv.py`  
**Package:** `rogen_aging.ukb.mock_clinical`  
**Output:** `test_data/mock_clinical_data.csv` (default)

## Overview

The synthetic UK Biobank data generator produces fake tabular data that mimics UK Biobank format. It is intended for pipeline development and testing **before real data arrives**, and is safe to commit to GitHub — no real participant identifiers or sensitive data are used.

## Provenance and assurance

### Method

`generate_synthetic_ukb_data` in `src/rogen_aging/ukb/mock_clinical.py` uses one NumPy generator, `np.random.default_rng(seed)`. The CLI `--seed` defaults to 42. `--seed 0` passes `None`, which leaves the generator unseeded. The Python function also defaults `seed` to 42.

When you do not override them, row count, age bounds, EAA standard deviation, and SNP minor allele frequency come from `ukb` in `config/default.yaml`: `mock_n_samples` 1000, `mock_age_min` 40, `mock_age_max` 80, `mock_eaa_std` 5.0, `mock_maf` 0.2.

- `Sample_ID` is not random. It is `MOCK_` plus an 8-digit index from 1 to n (`MOCK_{i:08d}`).
- `Age`: `rng.integers(min_age, max_age + 1)` (inclusive).
- `Sex`: `rng.integers(0, 2)` (0 or 1).
- `BMI`: `rng.uniform(15.0, 50.0)`.
- `AD_diagnosis`: `rng.binomial(1, 0.02)`.
- `EAA`: `rng.normal(loc=eaa_mean, scale=eaa_std)` with `eaa_mean` default 0.0.
- `rs_mock_001` through `rs_mock_005`: dosage 0, 1, or 2. Probabilities are Hardy-Weinberg at `mock_maf`: `(1-q)^2`, `2q(1-q)`, and `q^2`. Each SNP column is its own `rng.choice([0, 1, 2], p=probs)`.

### Purpose

Pipeline development and testing before real data access.

### Code

- `src/rogen_aging/ukb/mock_clinical.py`
- `scripts/ukb/mock_clinical_csv.py`
- `uv run rogen-ukb-mock-clinical`

### Assurance

No individual-level UKB data was used. No value is copied or shuffled from a real participant. IDs are `MOCK_` plus eight digits. They are not 7-digit UKB IDs.

## Columns

| Column | Description | Values |
|--------|-------------|--------|
| `Sample_ID` | Synthetic sample identifier | `MOCK_00000001`, `MOCK_00000002`, … |
| `Age` | Age in years | Uniform over `[min_age, max_age]` (CLI default **40–80**; pass different bounds via the Python API) |
| `Sex` | Binary sex code | `0` or `1` (`rng.integers(0, 2)`) |
| `BMI` | Body mass index (kg/m²) | Uniform **15–50** |
| `AD_diagnosis` | Synthetic Alzheimer’s case flag | `0` or `1` (~2% prevalence) |
| `EAA` | Epigenetic Age Acceleration | Normal(0, 5) by default |
| `rs_mock_001` … `rs_mock_005` | Dummy SNP genotypes | 0 (ref/ref), 1 (ref/alt), 2 (alt/alt) |

SNP genotypes follow a Hardy–Weinberg distribution with minor allele frequency (MAF) 0.2 by default.

## Usage

### Basic (1000 samples, default output)

```bash
uv run rogen-ukb-mock-clinical
```

Writes to `test_data/mock_clinical_data.csv`.

### Custom sample count and output path

```bash
uv run rogen-ukb-mock-clinical --n-samples 500 --output data/synthetic_cohort.csv
```

### Reproducibility

Use `--seed` for reproducible random data:

```bash
uv run rogen-ukb-mock-clinical --seed 42
```

Use `--seed 0` to disable the seed (non-deterministic).

### All options

```bash
uv run rogen-ukb-mock-clinical --help
```

| Option | Short | Default | Description |
|--------|-------|---------|-------------|
| `--n-samples` | `-n` | 1000 | Number of synthetic samples |
| `--output` | `-o` | `test_data/mock_clinical_data.csv` | Output CSV path |
| `--seed` | `-s` | 42 | Random seed (0 = no seed) |

## Example Output

```csv
Sample_ID,Age,Sex,BMI,AD_diagnosis,EAA,rs_mock_001,rs_mock_002,rs_mock_003,rs_mock_004,rs_mock_005
MOCK_00000001,43,1,24.8,0,7.17,0,0,1,0,0
MOCK_00000002,71,0,28.2,0,0.46,1,0,0,1,0
MOCK_00000003,66,1,31.5,0,2.90,1,0,0,1,1
...
```

## Automated tests

Pytest coverage lives in **`tests/test_mock_clinical_csv.py`**: it calls `rogen_aging.ukb.mock_clinical.generate_synthetic_ukb_data()` with a small row count, checks required column names, and asserts plausible ranges. Run from the repo root after `uv sync --extra dev`:

```bash
uv run pytest tests/test_mock_clinical_csv.py
```

## Security and Compliance

- **Sample_ID prefix:** `MOCK_` (not `UKB_`) so the pre-commit hook does not block commits.
- **Whitelisted:** The script and `test_data/mock_clinical_data.csv` are excluded from the UK Biobank security content scan.
- **No real data:** All values are synthetic. Safe for public repositories.

## Use Cases

1. **Pipeline development** — Test analysis code before Romanian or UK Biobank data is available.
2. **CI/CD** — Run integration tests on synthetic data without real participant data.
3. **Documentation** — Demonstrate expected input formats for downstream tools.
4. **Tutorials** — Provide reproducible example data for training.

## Related Documentation

- [Synthetic UKB-RAP Folder Generator](SYNTHETIC_UKB_RAP_GENERATOR.md) — phenotype CSV + LA-SNP VCF layout
- [UK Biobank Pre-Commit Hook](UKB_PRE_COMMIT_HOOK.md) — Security checks and whitelisting
- [WORKFLOWS.md](WORKFLOWS.md) — UKB workflow index

---

**Last Updated:** May 31, 2026
