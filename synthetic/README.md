# synthetic

Everything in this directory is synthetic. It was written by `scripts/make_synthetic_methylation.py` for clock-harness checks. It is not UK Biobank data. No individual-level UKB data was used.

The run draws ages and beta values with NumPy from seed `20260830`, then adjusts the beta matrix so the fixture clock tracks age plus a fixed Gaussian residual. The method, seed, and column layout are in `GENERATION_PARAMS.json`. That file has `"synthetic": true`.

- `SYNTHETIC — metadata.csv` starts with `# synthetic: true`. Sample IDs are `SYN` plus four digits.
- `SYNTHETIC — beta_matrix.parquet` has schema metadata `synthetic=true`.
- `SYNTHETIC — clock_metrics.json` has `"synthetic": true`. The numbers are harness output on this synthetic matrix. They are not a performance estimate.
- `SYNTHETIC — Figure_Epigenetic_Clock_Panels.png` and `.pdf` are figures from that same run.
- `SYNTHETIC_RUN_REPORT.md` is the pass/fail record for the harness.

Do not treat these files as real cohort results.
