# INPUT_MANIFEST corrections proposal (Y6)

Proposal only. **`INPUT_MANIFEST.md` was not edited.**

| Path in INPUT_MANIFEST | Observed on disk (overnight worktree) | Proposed correction | Evidence |
|------------------------|----------------------------------------|---------------------|----------|
| `data/external/Human.MitoCarta3.0.xlsx` | Missing `.xlsx`. Present (gitignored download): `data/external/Human.MitoCarta3.0.xls` | Change DOES NOT EXIST / script default note to official **`.xls`**, or list both: code default `.xlsx` vs Broad download `.xls` | Broad URL ends in `.xls`; SHA-256 `e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2`; `docs/mitocarta_input.md`; `docs/overnight_stops/X3_STOP.md` / `Y3_STOP.md` |
| `data/cache/eqtl_catalogue/` | Present after V5 December run (gitignored cache) | EXISTS note: default cache directory may be populated after live query; still gitignored | Directory listing; `outputs/eqtl_run_manifest.json` `cache_dir` |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | Source **present** on this overnight branch (recovered in T8) | Move from DOES NOT EXIST to EXISTS / scripts inventory | File on disk; overnight T8 |
| `models/methylation_clock_v1.joblib` | Missing in overnight worktree; present in original checkout | Note worktree vs original checkout availability | `docs/clock_inputs_audit.md` |
| `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | Reachable via `data/dryrun` → original checkout symlink | Note symlink dependency for overnight worktree | `ls -la data/dryrun` |
| `results/eqtl_associations_full.csv` | Missing under `results/`; live associations at gitignored `outputs/eqtl_associations_full.csv` | Distinguish historical `results/` path from overnight `outputs/` run path | File search; `docs/eqtl_run_summary.md` |
| `data/external/mtdna_validation_samples.csv` | Still absent | Keep DOES NOT EXIST; U8 schema columns are `sample_id,expected_haplogroup,haplogroup_source,alignment_accession,access` (extract-side legacy mapping documented separately) | `docs/mtdna_validation_samples_REQUEST.md`; `docs/mtdna_column_mapping.md` |
| Git branch listed as `docs/ukb-policy-alignment` | Current overnight branch is `overnight/2026-12-17` | Manifest git section is a point-in-time inventory (2026-12-16); do not treat as live branch tip | `git branch --show-current` |
| Test collection **247** | HEAD now higher (overnight adds tests) | Record that 247 was collect-only at inventory time; live counts live in `docs/overnight_run_report.md` | Inventory §4 vs overnight report |

No threshold changes. No sample/variant drops.
