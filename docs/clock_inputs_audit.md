# Clock inputs audit (read only)

No download, train, or fit was run for this audit. Paths are relative to the
overnight worktree `/Users/mityatoren/code/rogen-overnight` unless noted.

## Model path and estimator class (from code + local load)

| Item | Value | Source |
|------|-------|--------|
| Primary model path (config) | `models/gse40279_hannum450k_elasticnet.joblib` | `config/default.yaml:10` (`paths.models.clock_elasticnet`) |
| Same path (ONT vs bisulfite default) | `models/gse40279_hannum450k_elasticnet.joblib` | `scripts/clock/ont_vs_bisulfite_genomewide.py:55` |
| Same path (long-read compare) | `models/gse40279_hannum450k_elasticnet.joblib` | `scripts/clock/compare_longread_vs_bisulfite.py:30` |
| Fallback model path (config) | `models/methylation_clock_v1.joblib` | `config/default.yaml:11` (`paths.models.clock_joblib_fallback`) |
| Loader | `load_model` / `load_elasticnet_clock` | `src/rogen_aging/clock/evaluate.py:45`; `scripts/clock/evaluate_methylation_clock.py:188` |
| Loaded class (primary joblib) | `sklearn.pipeline.Pipeline` | `joblib.load` of primary model this session |
| Pipeline steps | `imputer`, `elasticnet` | same load |
| Final estimator class | `sklearn.linear_model._coordinate_descent.ElasticNetCV` | same load |
| `feature_names_in_` count | 8000 | same load |

## Requirement table

| Requirement | Code location (file:line) | Exists in this worktree | Size (bytes) | SHA-256 |
|-------------|---------------------------|-------------------------|--------------|---------|
| Hannum retrain joblib | `config/default.yaml:10`; `scripts/clock/ont_vs_bisulfite_genomewide.py:55`; `scripts/clock/compare_longread_vs_bisulfite.py:30` | y | 205581 | `8fcc189466afee6ff8599bc3a29c26e6c660718c3b03f8fe345060626d9e5c21` |
| Hannum coefficients CSV | beside model (INPUT_MANIFEST); not a script default path | y | 314214 | `6bb68b36bf3d8f21cdc3283e27b40f631dc5b94bdf094bc1569bc07ed629e8ca` |
| Hannum nonzero CpG weights CSV | beside model (INPUT_MANIFEST) | y | 71283 | `49201f5de7f8c72bd054a38fcb6cc434d1a1ba896c3c51777608321c6c5ab265` |
| Fallback clock joblib | `config/default.yaml:11`; `scripts/clock/evaluate_methylation_clock.py:60` | n | — | — |
| HM450 probe annotation CSV | `config/default.yaml:15`; `scripts/clock/evaluate_methylation_clock.py:63` | n | — | — |
| Zhou HM450 hg38 manifest | `scripts/clock/ont_vs_bisulfite_genomewide.py:54`; `scripts/clock/compare_longread_vs_bisulfite.py:29` | n | — | — |
| Chr20 metrics JSON (`min_depth`) | `scripts/clock/ont_vs_bisulfite_genomewide.py:52`; `scripts/clock/compare_longread_vs_bisulfite.py:31` | y | 1604 | `f4164d6dd55eca81b5671883780d6b84775de48b15bb7453bad86a04f5cc9721` |
| pyaging cache directory | `scripts/clock/ont_vs_bisulfite_genomewide.py:56` (`pyaging_data/`) | n (path absent / empty) | — | — |
| Horvath annotation table | `config/default.yaml` → `paths.methylation.horvath_annotation` → `test_data/gb-2013-14-10-r115-S3.csv` via `evaluate_methylation_clock.py:65` | y (fixture under `test_data/`) | (not re-hashed here; tracked fixture) | — |

### Note on files present only in the original checkout

Read-only original `/Users/mityatoren/code/rogen_aging` has:

| Path | Size | SHA-256 |
|------|------|---------|
| `models/methylation_clock_v1.joblib` | 14324 | `69ff1eb607c5964198faad15e70bd749cfdd94cd949a71ced7d6cf688c7b2bbf` |
| `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | 28881309 | `668a11ea624b3e645aab963dca048bdd4628ae5d297732867c91525c831cf191` |

Those paths are **not** present under this overnight worktree’s `data/dryrun/` (directory absent) or `models/methylation_clock_v1.joblib` (gitignored and not checked out into the worktree).

## pyaging runtime fetch (package source only)

Lockfile names **pyaging** (`pyproject.toml` / `uv.lock`). From installed package source
(`.venv/.../pyaging/utils/_hf.py`):

- Downloads via `huggingface_hub.hf_hub_download`
- Shared data repo id: `lucascamillomd/pyaging-data` (`REPO_ID`)
- Per-clock repo pattern: `pyaging/<clock_name>` (`CLOCKS_OWNER = "pyaging"`)
- Weight filename: `<clock_name>.pt`
- `dir="pyaging_data"` argument is retained for backward compatibility; comments state Hugging Face uses its **standard Hub cache**
- Clocks named in ONT script: `horvath2013`, `hannum` (`ont_vs_bisulfite_genomewide.py:49`)

No pyaging clock weights were downloaded for this audit.
