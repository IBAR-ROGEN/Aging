# Dry-run SAMPLE vs overnight bedMethyl merge scripts

**Read-only sample:** `/Users/mityatoren/code/rogen_aging/data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz`  
**Size (stat):** 747861972 bytes  
**Prior QC (read-only):** `/Users/mityatoren/code/rogen_aging/outputs/merge_qc.json`

## Outcome

| Comparison | Result |
|------------|--------|
| Byte-identical re-run of SAMPLE via overnight `pool_bedmethyl_haplotypes.py` | **not comparable** — full 748MB regenerate not run this session |
| Contig order of SAMPLE (first chroms streamed) | `chr1`, `chr2`, `chr3`, `chr4`, `chr5` (matches `.fai` order) |
| `merge_qc.json` `chromosome_order_matches_fai` | `true` |
| `merge_qc.json` `totals_check.coverage_mismatch_count` | `0` |

Synthetic unit tests for `pool_bedmethyl_haplotypes.py`: coverage sum + `.fai` order; `coverage_mismatch_count == 0`.  
Recovered `pool_wf_mods_bedmethyl.py` unit test: per-site count sum on tiny fixture.
