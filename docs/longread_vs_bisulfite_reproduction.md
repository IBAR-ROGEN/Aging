# Long-read vs bisulfite reproduction (X5)

Re-ran `scripts/clock/compare_longread_vs_bisulfite.py` on existing local inputs
with current thresholds/regions. Temporary partition work written under
`/tmp/rogen_x5_longread_work` (deleted after the run). Summary compared to the
prior file from the original checkout.

## Inputs used

Overnight worktree lacked `data/dryrun/`; a **read-only symlink** pointed at the
original checkout’s dry-run tree (original not modified):

| Input | Path | Present |
|-------|------|---------|
| Merged bedMethyl | `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz` | y (via symlink) |
| Bisulfite cov | `data/dryrun/ont_vs_bisulfite/CpG.gz.bismark.cov.gz` | y |
| Zhou manifest | `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | y |
| FASTA index | `data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai` | y |
| Clock model | `models/gse40279_hannum450k_elasticnet.joblib` | y |
| Chr20 metrics | `analysis/dryrun/hg002_ont_methylation_metrics.json` | y |
| Merge QC | `outputs/merge_qc.json` (copied from original outputs; gitignored) | y |

Threshold: `min_depth=10` from chr20 metrics (unchanged).
Model class: `sklearn.pipeline.Pipeline`.

## Result vs prior summary

Prior file: `/Users/mityatoren/code/rogen_aging/outputs/longread_vs_bisulfite_summary.md`  
New file: `outputs/longread_vs_bisulfite_summary.md` (gitignored)

`diff -u` of prior vs new: **empty (byte-identical markdown)**.

| Metric | Value |
|--------|------:|
| All shared CpGs n | 27578816 |
| All Pearson r | 0.977356 |
| All Spearman rho | 0.946576 |
| All MAD | 0.051579 |
| Clock CpGs n | 7908 |
| Clock Pearson r | 0.978443 |
| Clock Spearman rho | 0.932566 |
| Clock MAD | 0.050021 |
| Known Zhou probes both assays | 5/5 |

Exit code: **0**. Wall time ~158 s (Asia/Jerusalem session). Temps removed from `/tmp`.
