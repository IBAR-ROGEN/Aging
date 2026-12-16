# Synthetic UKB-RAP Folder Generator

**Project:** IBAR-ROGEN Aging  
**Activity:** 2.1.8.1  
**CLI:** `uv run rogen-ukb-mock-rap`  
**Script:** `scripts/ukb/mock_rap_folder.py`  
**Package:** `rogen_aging.ukb.mock_rap`  
**Output:** `test_data/mock_ukb_rap/` (default)

## Overview

This tool writes a **UK Biobank RAP-style directory** with two joinable artefacts:

1. **Phenotype table** — CSV keyed by synthetic `eid`
2. **Genotype VCF** — LA-SNP VCF restricted to the ~70 SNPs in the offline manifest, with sample columns matching `eid`

All participant identifiers and genotypes are **strictly synthetic**. No real UKB EIDs or participant data are used. Safe for GitHub when only the **code** is committed; generated `.vcf` and phenotype CSV outputs are git-ignored by default (see [Security and compliance](#security-and-compliance)).

Genotype simulation reuses **`rogen_aging.vcf`** (Hardy–Weinberg sampling, EUR-like allele frequencies, `GT:AD:DP:GQ` FORMAT fields).

## Provenance and assurance

### Method

`generate_ukb_rap_mock` in `src/rogen_aging/ukb/mock_rap.py` uses one NumPy generator, `np.random.default_rng(seed)`. The CLI `--seed` is optional. If you omit it, the generator is unseeded.

IDs are not random. `synthetic_eids` writes `SYN_EID_` plus a zero-padded index from 1 to n. The width is `max(8, len(str(n_samples)))`.

`generate_phenotype_table` draws the phenotype columns. Age bounds are 40 and 80 inclusive. The CLI does not change them.

- `age`: `rng.integers(40, 81)`.
- `sex`: `rng.integers(0, 2)` (0 or 1).
- `parental_longevity`: `rng.binomial(1, 0.15)`.
- `ad_diagnosis_code`: `rng.binomial(1, 0.02)`. If the flag is 1, `rng.choice` picks one of `G30.0`, `G30.1`, `G30.8`, `G30.9`, `F00.0`, `F00.1`. If the flag is 0, the cell is empty.
- `pd_diagnosis_code`: `rng.binomial(1, 0.008)`. If the flag is 1, `rng.choice` picks one of `G20`, `G21.0`, `G21.1`, `G21.2`, `G22`. If the flag is 0, the cell is empty.
- Frailty columns: five probabilities from `rng.uniform(0.05, 0.25)`, one per column. Each column is then `rng.binomial(1, prob)`. The columns are `frailty_weight_loss`, `frailty_exhaustion`, `frailty_weakness`, `frailty_slowness`, and `frailty_low_activity`.

rsID, chromosome, and GRCh38 position are read from the SNP manifest. They are not drawn. For each manifest row, `iter_manifest_variant_lines` draws alleles and genotypes with helpers in `src/rogen_aging/vcf/synthetic.py`.

- Reference and alternate bases: two different letters from A, C, G, and T (`random_snp_alleles`).
- Alternate allele frequency: `rng.uniform(0.01, 0.5)` (`draw_site_alt_frequency`).
- Genotype 0, 1, or 2: Hardy-Weinberg probabilities at that frequency (`draw_genotypes_hardy_weinberg`).
- Read depth: Poisson with mean `--mean-depth` (config default 32.0), then at least 1 (`simulate_ad_dp_gq`).
- Allelic depth: for genotype 0 or 2, a binomial count with error rate 0.005. For genotype 1, a binomial split at 0.5.
- Genotype quality is computed in `simulate_ad_dp_gq` from those draws. Homozygous calls get 99. Heterozygous calls get a bounded integer from the allelic split.
- QUAL is the constant 60. FILTER is PASS. INFO `AC`, `AN`, and `AF` are counts of the drawn genotypes.

### Purpose

Pipeline development and testing before real data access.

### Code

- `src/rogen_aging/ukb/mock_rap.py`
- `src/rogen_aging/vcf/synthetic.py` (allele, genotype, and depth draws)
- `scripts/ukb/mock_rap_folder.py`
- `uv run rogen-ukb-mock-rap`

### Assurance

No individual-level UKB data was used. No value is copied or shuffled from a real participant. IDs are `SYN_EID_` plus at least eight digits. They are not 7-digit UKB IDs.

## Output layout

```
test_data/mock_ukb_rap/
├── phenotypes/
│   └── ukb_phenotypes.csv
└── genotypes/
    └── ukb_la_snps.vcf
```

Both files include an **Activity 2.1.8.1** safety header noting the cohort is synthetic.

## Phenotype columns (v2 dictionary)

| Column | Description |
|--------|-------------|
| `eid` | Synthetic participant ID (`SYN_EID_00000001`, … — not real 7-digit UKB EIDs) |
| `age` | Age in years (uniform 40–80 by default) |
| `sex` | Binary sex code (`0` / `1`) |
| `parental_longevity` | Parental longevity flag (`0` / `1`) |
| `ad_diagnosis_code` | Synthetic ICD-10-style AD code, or empty string |
| `pd_diagnosis_code` | Synthetic ICD-10-style PD code, or empty string |
| `frailty_weight_loss` | Frailty component (`0` / `1`) |
| `frailty_exhaustion` | Frailty component (`0` / `1`) |
| `frailty_weakness` | Frailty component (`0` / `1`) |
| `frailty_slowness` | Frailty component (`0` / `1`) |
| `frailty_low_activity` | Frailty component (`0` / `1`) |

## Prerequisites

Build the LA-SNP manifest once (offline Ensembl lookup; no participant data):

```bash
uv run rogen-ukb-manifest build \
  --input overlapping_genes_with_snps.xlsx \
  --output analysis/ukb_snp_manifest_v0.1.csv
```

The default mock RAP folder (`test_data/mock_ukb_rap/`) is **not committed** — generate it with `uv run rogen-ukb-mock-rap` before integration or notebook workflows that expect phenotype/VCF fixtures on disk.

Optionally validate public allele frequencies (1KG extract + gnomAD comparison) before generating synthetic data — see **[LA_SNP_PUBLIC_FREQUENCY_PIPELINE.md](LA_SNP_PUBLIC_FREQUENCY_PIPELINE.md)**.

See `notebooks/05_ukb_exploration/UKB_LA_SNP_FirstContact.ipynb` for manifest sanity checks.

## Usage

### Basic (1000 samples, default output)

```bash
uv run rogen-ukb-mock-rap
```

Writes under `test_data/mock_ukb_rap/` using `analysis/ukb_snp_manifest_v0.1.csv`.

### Custom cohort size and seed

```bash
uv run rogen-ukb-mock-rap \
  --n-samples 500 \
  --snp-manifest analysis/ukb_snp_manifest_v0.1.csv \
  --output-dir data/mock_ukb_rap/ \
  --seed 42
```

### All options

```bash
uv run rogen-ukb-mock-rap --help
```

| Option | Short | Default | Description |
|--------|-------|---------|-------------|
| `--n-samples` | `-n` | 1000 | Number of synthetic participants |
| `--snp-manifest` | | `analysis/ukb_snp_manifest_v0.1.csv` | LA-SNP manifest CSV (rsID + GRCh38 coords) |
| `--output-dir` | `-o` | `test_data/mock_ukb_rap/` | Root directory for RAP-style layout |
| `--seed` | `-s` | unset | Random seed for reproducibility |
| `--mean-depth` | | 32.0 | Mean simulated read depth per site |
| `--verbose` | `-v` | off | Enable debug logging |

## VCF content

- **VCF v4.2** with GRCh38 `##contig` lines (chr1–chr22)
- One row per manifest SNP (`ID` = rsID), genome-sorted
- **FORMAT:** `GT:AD:DP:GQ` per sample; sample column names = `eid` values
- Hardy–Weinberg genotypes with EUR-like alternate-allele frequencies in [0.01, 0.5]

## Automated tests

**`tests/test_ukb_mock_gen.py`** builds a 70-row manifest fixture under pytest’s `tmp_path`, runs `generate_ukb_rap_mock()`, and checks:

- Phenotype and VCF share the same `eid` set
- VCF contains exactly **70** variant rows
- All v2 phenotype dictionary columns are present

```bash
uv run pytest tests/test_ukb_mock_gen.py
```

## Security and compliance

- **Synthetic EIDs:** `SYN_EID_*` prefix — not real UKB 7-digit participant IDs.
- **Whitelisted paths:** `scripts/ukb/mock_rap_folder.py` and package `src/rogen_aging/ukb/` are excluded from the UK Biobank pre-commit content scan (see [UKB_PRE_COMMIT_HOOK.md](UKB_PRE_COMMIT_HOOK.md)).
- **Generated outputs:** `.vcf` files are blocked by the pre-commit hook; phenotype CSVs under `test_data/` are git-ignored except for explicitly whitelisted fixtures. Keep generated RAP folders under `data/` or local paths.

## Related documentation

- [LA-SNP Public Frequency Pipeline](LA_SNP_PUBLIC_FREQUENCY_PIPELINE.md) — manifest, 1KG extract, gnomAD comparison
- [UKB Integration Pipeline](UKB_INTEGRATION_PIPELINE.md) — synthetic join + association scan (Activity 2.1.11.1)
- [Synthetic UK Biobank Data Generator](SYNTHETIC_UKB_GENERATOR.md) — tabular mock clinical CSV
- [Synthetic Romanian Cohort VCF Generator](SYNTHETIC_ROMANIAN_VCF_GENERATOR.md) — general-purpose streaming VCF generator
- [WORKFLOWS.md](WORKFLOWS.md) — UKB workflow index

---

**Last updated:** May 31, 2026
