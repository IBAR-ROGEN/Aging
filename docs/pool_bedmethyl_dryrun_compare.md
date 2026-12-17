# Dry-run SAMPLE vs overnight bedMethyl merge scripts

**U7 status:** **PARTIAL** (not DONE) — see `docs/overnight_stops/U7_STOP.md`.  
**V2 status:** **DONE** for lex default compare (both scripts on hap inputs).

**Read-only sample:** `/Users/mityatoren/code/rogen_aging/data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz`  
**Size (stat):** 747861972 bytes  
**Prior QC (read-only):** `/Users/mityatoren/code/rogen_aging/outputs/merge_qc.json`  
**FASTA `.fai` (read-only):** `/Users/mityatoren/code/rogen_aging/data/dryrun/hg002_shortread/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai`

## Disk / process gate

- Free space (V2): **~52 GiB** available on data volume (`df -h`); need ≥ `3 × 748 MiB` ≈ 2.19 GiB → **passed**.
- Temps under `/tmp/rogen-pool-v2-*` **outside** the repo; **deleted** after SHA compare.

## U7 attempt (`.fai` order; historical)

Command required `.fai` order (pre–`--contig-order` flag). Exit **1**:

```text
RuntimeError: not sorted in …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz: (1, 10384, 'h') after (18, 58607114, 'm')
```

Inputs were not re-sorted. See `docs/overnight_stops/U7_STOP.md`.

## V2: both scripts, lexicographic order (default)

Inputs (READ-ONLY original checkout):

- `SAMPLE.wf_mods.1.bedmethyl.gz`
- `SAMPLE.wf_mods.2.bedmethyl.gz`
- `SAMPLE.wf_mods.ungrouped.bedmethyl.gz`

| Script | Command flags | Exit | gzip bytes | rows_out |
|--------|---------------|------|------------|----------|
| `pool_wf_mods_bedmethyl.py` (recovered) | `--out …/recovered.bedmethyl.gz` | **0** | 729361495 | 58045404 (`rows_in` 133398946; `skipped_other_code` 3481163) |
| `pool_bedmethyl_haplotypes.py` | `--contig-order lexicographic --out …/lex.bedmethyl.gz --qc …/lex_qc.json` | **0** | 729361489 | 58045404 |

### Decompressed SHA-256 (streams compared; gzip headers may differ)

| Stream | SHA-256 | Decompressed bytes |
|--------|---------|--------------------|
| recovered | `ca3d1e2ccb9ca0e27e101ce5bc0d74432a8a67dbd36848fa5c98d6d3b22c4646` | 4703411446 |
| lex re-impl | `ca3d1e2ccb9ca0e27e101ce5bc0d74432a8a67dbd36848fa5c98d6d3b22c4646` | 4703411446 |

**Identical** → streaming row-by-row diff **not required**.

### Lex re-impl QC (`lex_qc.json`)

| Check | Value |
|-------|-------|
| `contig_order` | `lexicographic` |
| `chromosome_order_matches_planned` | `true` |
| `totals_check.coverage_mismatch_count` | **0** |
| `emitted_contig_order` (first) | `chr1`, `chr10`, … (lex) |

### Opt-in `.fai` mode

`--contig-order fai` still fails loudly on these lex-ordered haplotype inputs (unit test + U7 error text). Inputs are never silently re-sorted.

## Prior QC checks (read-only `merge_qc.json` for SAMPLE.merged)

| Check | Value |
|-------|-------|
| `chromosome_order_matches_fai` | `true` |
| `totals_check.coverage_mismatch_count` | `0` |
| `emitted_contig_order` (first 8) | `chr1` … `chr8` (`.fai` order) |
| Input haplotype contig order | `chr1`, `chr10`, … (lexicographic) |

## Outcome table

| Comparison | Result |
|------------|--------|
| Recovered vs lex re-impl (decompressed SHA-256) | **identical** (`ca3d1e2c…4646`) |
| Coverage mismatch (lex QC) | **0** |
| Byte re-run vs SAMPLE.merged (`.fai`-ordered historical merge) | not the V2 acceptance target; SAMPLE remains `.fai`-ordered per prior QC |
| U7 fai-order acceptance | **PARTIAL** — STOP file |
| V2 lex default acceptance | **DONE** |

## Related

- `--contig-order {lexicographic,fai}` on `scripts/clock/pool_bedmethyl_haplotypes.py` (default lexicographic).
- Design split: `docs/pool_bedmethyl_comparison.md`.
- STOP: `docs/overnight_stops/U7_STOP.md`.
- Fixture tests: lex output == recovered byte-for-byte; fai on lex input raises `not sorted`; totals mismatch 0.
