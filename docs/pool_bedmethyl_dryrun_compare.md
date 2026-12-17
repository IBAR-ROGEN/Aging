# Dry-run SAMPLE vs overnight bedMethyl merge scripts

**U7 status:** **PARTIAL** (not DONE) — see `docs/overnight_stops/U7_STOP.md`.

**Read-only sample:** `/Users/mityatoren/code/rogen_aging/data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz`  
**Size (stat):** 747861972 bytes  
**Prior QC (read-only):** `/Users/mityatoren/code/rogen_aging/outputs/merge_qc.json`  
**FASTA `.fai` (read-only):** `/Users/mityatoren/code/rogen_aging/data/dryrun/hg002_shortread/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai`

## Disk / process gate (U7)

- Free space on data volume: **~17 GiB** available (`df -h`); need ≥ `3 × 748 MiB` ≈ 2.19 GiB → **passed**.
- No long-running analysis jobs observed; system UI processes were active.
- Temp directory created **outside** the repo under `/tmp/rogen-pool-dryrun-*` and **deleted** after the attempt.

## Attempt: `pool_bedmethyl_haplotypes.py` on per-haplotype inputs

Command (inputs read-only from original checkout):

```bash
uv run python scripts/clock/pool_bedmethyl_haplotypes.py \
  --fai …/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai \
  --out /tmp/…/remerged.bedmethyl.gz \
  --qc /tmp/…/remerge_qc.json \
  …/SAMPLE.wf_mods.1.bedmethyl.gz \
  …/SAMPLE.wf_mods.2.bedmethyl.gz \
  …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz
```

| Result | Value |
|--------|-------|
| Exit code | **1** |
| Error | `RuntimeError: not sorted in …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz: (1, 10384, 'h') after (18, 58607114, 'm')` |
| Cause | Haplotype inputs are in **lexicographic** contig order (`chr1`, `chr10`, …) per `merge_qc.json` `haplotypes.*.contig_order` and live stream; re-impl requires **`.fai` order** (`chr1`, `chr2`, …) |
| Probe | `iter_sorted_rows` on hap1 raised after **25274186** rows at `chr19` → `chr2` transition |
| Partial temp output | ~330618351 bytes written before failure; deleted with temp dir |
| SHA-256 of decompressed streams vs SAMPLE | **not run** (no successful remerge) |
| Streaming row-by-row diff | **not run** (no successful remerge) |

No thresholds were changed. Inputs were not re-sorted or filtered.

## Prior QC checks (read-only `merge_qc.json`)

| Check | Value |
|-------|-------|
| `chromosome_order_matches_fai` | `true` |
| `totals_check.coverage_mismatch_count` | `0` |
| `emitted_contig_order` (first 8) | `chr1` … `chr8` (`.fai` order) |
| Input haplotype contig order | `chr1`, `chr10`, … (lexicographic) |

## Outcome table

| Comparison | Result |
|------------|--------|
| Byte-identical re-run via `pool_bedmethyl_haplotypes.py` | **not comparable** — script exits 1 on lex-ordered inputs |
| Decompressed SHA-256 vs SAMPLE | not computed |
| Row-by-row n_rows / n_differing / first 10 diffs | not computed |
| Chromosome-order check (prior QC) | matches `.fai` (`true`) |
| Coverage-totals mismatch count (prior QC) | `0` |
| U7 acceptance (SHA + row compare) | **PARTIAL** — STOP file records exact error |

## Related

- Design split: `docs/pool_bedmethyl_comparison.md` (lex recovered script vs `.fai` re-impl).
- STOP: `docs/overnight_stops/U7_STOP.md` (exact `RuntimeError: not sorted … (1, 10384, 'h') after (18, 58607114, 'm')`).
- Synthetic unit tests still pass for both scripts on tiny fixtures.
