# bedMethyl pool script comparison (report only)

Compares two scripts present on `overnight/2026-12-17`:

1. **Recovered:** `scripts/clock/pool_wf_mods_bedmethyl.py` (from
   `origin/chore/sept-followup-to-main` @ `82623fd`; overnight ruff/`dt.UTC` touch only)
2. **Re-implementation:** `scripts/clock/pool_bedmethyl_haplotypes.py` (authored on this branch)

Method: read both files on this branch; `git diff 82623fd HEAD --` for recovered;
`uv run pytest -q tests/test_pool_bedmethyl_haplotypes.py`. Neither script deleted or
merged away (R13).

## Role

Both stream haplotype-split modkit bedMethyl inputs (`heapq.merge`), keep codes
`m`/`h`, require strand `.`, sum count columns per `(chrom, start, code)`, recompute
percentages from summed counts (never average percentages), write gzip 18-column
modkit layout.

## Public / CLI surface

| Item | Recovered `pool_wf_mods_bedmethyl.py` | Re-impl `pool_bedmethyl_haplotypes.py` |
|------|----------------------------------------|----------------------------------------|
| Lines (this branch) | 166 | 205 |
| CLI | `argparse`: positional inputs + `--out` | `typer`: `--fai`, `--out-bed`, `--out-qc`, `inputs` |
| Core entry | `pool(paths, out) -> dict` | `merge_haplotypes(inputs, fai, out_bed, out_qc) -> dict` |
| Provenance | JSON beside out via `out.with_suffix(...).provenance.json` pattern in `main` | QC JSON path required (`--out-qc`) |
| SHA-256 of inputs/output | yes (`_sha256`) | no (QC focuses on order/coverage) |

## Contig order (main design split)

| | Recovered | Re-implementation |
|--|-----------|-------------------|
| Order source | Hard-coded `RANK = {c: i for i, c in enumerate(sorted(ALLOWED))}` — plain **text/lexicographic** order over `chr1–22,X,Y,M` | **FASTA `.fai` order** via `load_fai_order` |
| Contigs outside set | counted + skipped (`skipped_other_contig`) | skipped if not in `.fai` |
| Order QC | asserts each input sorted under `RANK`; provenance lists `contig_order_expected` | `chromosome_order_matches_fai` boolean; emitted vs planned contig list |

Lexicographic text order places `chr10` before `chr2`. `.fai` order follows the
reference index (typically `chr1, chr2, …`). Inputs sorted for one scheme are not
valid for the other without re-sort.

## Coverage / totals

| | Recovered | Re-implementation |
|--|-----------|-------------------|
| Merge rule | sum listed count columns; `%` from `n_mod/n_valid` | same sum indexes `(9,11–17)`; `%` from summed counts |
| Zero valid coverage | `assert` STOP | `RuntimeError` |
| Coverage totals QC | not computed as mismatch count | `_coverage_mismatch_count`; QC field `coverage_mismatch_count` (must be 0 on correct merge) |
| Per-chrom CpG counts | no | yes (`cpg_count_per_chromosome`) |

## Thresholds / filters

Both keep only `m`/`h`. Neither introduces new numeric thresholds for calling or
filtering beyond that code filter and strand/column checks (R4).

## Diff vs sept-followup recovered source

`git diff 82623fd HEAD -- scripts/clock/pool_wf_mods_bedmethyl.py`: **2 lines** —
`open(path)` vs `open(path, "rt")`; `dt.datetime.now(dt.UTC)` vs `dt.timezone.utc`
(ruff/Python 3.12 style). Algorithm unchanged from `82623fd`.

## Tests

`tests/test_pool_bedmethyl_haplotypes.py` (this branch only; not on `82623fd`):

1. `test_merge_sums_coverage_and_follows_fai_order` — re-impl
2. `test_recovered_pool_wf_mods_bedmethyl_sums` — recovered
3. `test_dryrun_sample_comparison_note` — documents dry-run compare status

Result: `uv run pytest -q tests/test_pool_bedmethyl_haplotypes.py` → **3 passed**, 2 warnings.

## Requirements table

| Requirement | Recovered | Re-implementation |
|-------------|-----------|-------------------|
| Stream-merge haplotype bedMethyl | yes | yes |
| Sum counts; recompute % (no average) | yes | yes |
| Keep m/h; strand `.` | yes | yes |
| Contig order from `.fai` | no (lexicographic ALLOWED) | yes |
| Chromosome-order QC vs `.fai` | no | yes |
| Coverage mismatch count == 0 check | no | yes |
| Input/output SHA-256 provenance | yes | no |
| Unit tests on this branch | exercised via test #2 | exercised via test #1 |

## Recommendation

Treat them as complementary, not interchangeable: the recovered script matches the
historical wf-mods **lexicographic** contig contract and SHA provenance; the
re-implementation matches **`.fai` genome order** and explicit order/coverage QC
needed for SAMPLE dry-run checks documented in `docs/pool_bedmethyl_dryrun_compare.md`.
Keep both until a single order contract is chosen deliberately; do not delete or
merge away either in this session (R13). For new merges against a reference `.fai`,
prefer the re-implementation; for reproducing prior lexicographic pooled outputs,
prefer the recovered script.
