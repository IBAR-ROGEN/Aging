# EqtlTabixClient comparison (report only)

Compares **this branch** (`overnight/2026-12-17` at comparison HEAD) vs
`origin/feature/eqtl-tabix-client` @ `7f4bff0`.
Method: `git show` / `git diff` without checking out the other branch; other-side
unit tests run in a throwaway detached worktree at `7f4bff0` that was removed
afterward. Neither implementation was deleted or merged (R13).

## Public API

Both sides expose the same public surface in `src/rogen_aging/eqtl/`:

| Symbol | This branch | `7f4bff0` |
|--------|-------------|-----------|
| `PanelVariant`, `DatasetRef`, `QueryPairResult`, `RateLimiter` | present | present |
| `EqtlTabixClient` | present | present |
| `load_metadata_table`, `resolve_gtex_ge_datasets`, `brain_and_blood_subset` | present | present |
| `check_assembly`, `file_url`, `cache_path`, `region_string` | present | present |
| `fetch_header`, `query_pair`, `parse_tabix_rows` | present | present |
| `apply_bh_within_query`, `variant_allele_status`, `local_tabix_query` | present | present |
| `download_metadata_r7`, `http_url_is_ftp_ebi` | present | present |
| `benjamini_hochberg`, `summarize_significant_counts` (`stats.py`) | present | present |

Line counts: this `client.py` 640 / `stats.py` 121; other `client.py` 630 / `stats.py` 117.
Diff vs `7f4bff0` for eQTL paths: 6 files, +140/−44 (mostly overnight note, SSL/certifi,
ruff formatting, smoke script / docs).

## Five allele statuses

Identical on both sides (`VARIANT_ALLELE_STATUSES`):

1. `allele not represented in resource`
2. `variant absent from all datasets`
3. `no significant association`
4. `significant`
5. `query failed`

Pair statuses (`PAIR_STATUSES`) also identical: `returned`, `no data`, `error`.

## 2s rate limit

Both: `MIN_REQUEST_INTERVAL_S = 2.0` wired through `RateLimiter` and
`EqtlTabixClient(..., min_interval_s=...)`. Confirmed in source on both tips.

## Retries / backoff

Both: `DEFAULT_MAX_RETRIES = 4`. On failure, sleep
`self.limiter.interval_s * (2 ** (attempt - 1))` (exponential backoff off the
2s interval) in `fetch_header` and `query_pair`.

## Disk cache

Both: `cache_path` → `{cache_dir}/{dataset_id}__{rsid}.tsv` plus adjacent `.meta.json`
written after every attempt (including `error` / `no data`). Cache hit path validates
status ∈ `PAIR_STATUSES`.

## Header-before-parse

Both smoke scripts (`scripts/eqtl/smoke_eqtl_tabix.py`) call `fetch_header` and print
the real sumstats header before association parse. Parser uses the fetched header
(or cached header) in `parse_tabix_rows`. Observed header constant
`OBSERVED_SUMSTATS_HEADER` present on both.

## Assembly check

Both: `RESOURCE_ASSEMBLY = "GRCh38"`; `check_assembly` raises on panel ≠ resource
(no silent liftover). Primary-assembly contig filter via `PRIMARY_ASSEMBLY_CHROMS`.

## Metadata dataset resolution

Both: `resolve_gtex_ge_datasets` + `brain_and_blood_subset` on
`dataset_metadata_r7`-shaped tables. No functional diff in these methods
(`git diff 7f4bff0 HEAD -- src/rogen_aging/eqtl/client.py` shows no hunks inside them).

## BH scope

Both: within-query Benjamini–Hochberg on returned rows only
(`fdr_scope`: `"within-query Benjamini-Hochberg on returned rows only"`;
`FDR_THRESHOLD = 0.05`).

## Three counts

Both `summarize_significant_counts` keys:

- `n_significant_variants`
- `n_host_genes_of_significant_variants`
- `n_distinct_egenes`

(Plus `n_cis_significant_rows`.) Logic is the same; overnight-side diff is formatting only.

## Material difference on this branch

This branch adds **certifi SSL context** for HTTPS (`_ssl_context`, used by
`_http_get_bytes` and `download_metadata_r7`) so header/metadata fetches work when
the system CA store is incomplete. Other side uses default `urlopen` context.
Also: overnight docstring note; `cast(PairStatus, …)` instead of `# type: ignore`;
smoke / query script small wiring diffs; `docs/eqtl_smoke_test.md` only on this branch.

## Tests — count and content

| Side | File | `def test_` count | Names |
|------|------|-------------------|-------|
| This | `tests/test_eqtl_tabix_client.py` | 11 | header, assembly×2, local tabix parse, allele-not-represented, variant-absent, query-failed, BH+counts, resolve GTEx, pair vocabulary, cis-only |
| `7f4bff0` | same path | 11 | same names |

Plus shared `tests/test_query_eqtl_catalogue.py` (4 tests in the combined run below).

### Pytest results

- This branch: `uv run pytest -q tests/test_eqtl_tabix_client.py tests/test_query_eqtl_catalogue.py` → **15 passed**, 2 warnings.
- Other tip throwaway worktree at `7f4bff0`: same command after `uv sync --frozen --extra dev --extra seq` → **15 passed**, 2 warnings.

## Requirements table

| Requirement | This branch | `7f4bff0` |
|-------------|-------------|-----------|
| Public `EqtlTabixClient` API as above | yes | yes |
| Five allele statuses (exact strings) | yes | yes |
| Pair statuses returned/no data/error | yes | yes |
| ≥2s rate limit in code | yes (2.0s) | yes (2.0s) |
| Retries with exponential backoff | yes (4) | yes (4) |
| Disk cache of raw body + meta | yes | yes |
| Real header before parse | yes | yes |
| Assembly mismatch stops run | yes | yes |
| GTEx ge metadata resolution | yes | yes |
| BH within-query only | yes | yes |
| Three significance counts | yes | yes |
| Unit tests covering statuses/BH/assembly | 11+query | 11+query |
| TLS via certifi CA bundle | yes | no |

## Recommendation

Keep both tips until a deliberate merge: behavior and tests match, and the overnight
re-land is intentionally duplicated for a self-contained branch. Prefer landing the
**certifi SSL context** from this branch into whichever client is promoted, because it
is the only functional network fix and does not change rate limits, statuses, BH
scope, or counts. Do not delete either copy as part of this overnight session (R13).
