# test_data

Files named `mock_` in this directory are synthetic. They are for pipeline tests. They are not UK Biobank participant records. No individual-level UKB data was used to make them.

Each synthetic CSV starts with `# synthetic: true`. Readers must skip lines that start with `#`.

- `mock_clinical_data.csv` is a committed sample from `rogen-ukb-mock-clinical` (`src/rogen_aging/ukb/mock_clinical.py`). IDs are `MOCK_` plus eight digits. See [docs/SYNTHETIC_UKB_GENERATOR.md](../docs/SYNTHETIC_UKB_GENERATOR.md).
- `mock_clock_wide.csv` is a small synthetic wide table for `tests/test_clock_regression.py`. Probe IDs are `cg_test_*`. It is not a UKB extract.
- `mock_epigenetic_clinical.csv` is a small synthetic table for `scripts/eda/eda_mock_integration.py`. Sample IDs are `S001` and similar. It is not a UKB extract.

These files are not synthetic UKB data:

- `gb-2013-14-10-r115-S3.csv` is the published Hannum 2013 coefficient supplement. It is not UK Biobank data.
- `genomics_overlap_minimal.csv` is a small gene–SNP overlap table for the schema check. It is not UK Biobank participant data.

`mock_ukb_rap/` is written by `rogen-ukb-mock-rap` and is git-ignored. It is synthetic. IDs are `SYN_EID_` plus digits, not 7-digit UKB IDs. See [docs/SYNTHETIC_UKB_RAP_GENERATOR.md](../docs/SYNTHETIC_UKB_RAP_GENERATOR.md).
