# U7 STOP / PARTIAL — dry-run bedMethyl byte compare

**Status:** PARTIAL (not DONE)

**Why PARTIAL:** Acceptance required a successful re-merge of the dry-run haplotype bedMethyl inputs and a decompressed SHA-256 / streaming row compare against SAMPLE. The re-implementation exited before producing a complete merge, so byte compare and row diff were not run.

## Exact error text (failed `.fai`-order merge)

Command (inputs read-only from original checkout; temps under `/tmp` outside the repo):

```text
uv run python scripts/clock/pool_bedmethyl_haplotypes.py \
  --fai …/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai \
  --out /tmp/…/remerged.bedmethyl.gz \
  --qc /tmp/…/remerge_qc.json \
  …/SAMPLE.wf_mods.1.bedmethyl.gz \
  …/SAMPLE.wf_mods.2.bedmethyl.gz \
  …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz
```

Exit code: **1**

Exact exception text:

```text
RuntimeError: not sorted in …/SAMPLE.wf_mods.ungrouped.bedmethyl.gz: (1, 10384, 'h') after (18, 58607114, 'm')
```

(Path ellipsis matches `docs/pool_bedmethyl_dryrun_compare.md`; the live message used the absolute original-checkout path to the ungrouped file.)

Probe detail recorded in the compare doc: `iter_sorted_rows` on hap1 raised after **25274186** rows at the `chr19` → `chr2` transition under `.fai` ranking.

## Cause (no re-sort performed)

- Dry-run haplotype inputs are in **lexicographic** contig order (`chr1`, `chr10`, …).
- At U7 time, `pool_bedmethyl_haplotypes.py` required **`.fai` order** and fails loudly on the first unsorted key (no silent re-sort; inputs were not rewritten).

## What was not done

| Step | Result |
|------|--------|
| Complete remerge | failed (exit 1) |
| Decompressed SHA-256 vs SAMPLE | not run |
| Streaming row-by-row diff | not run |

Prior read-only QC (`merge_qc.json`): `chromosome_order_matches_fai=true`, `coverage_mismatch_count=0`.

See also: `docs/pool_bedmethyl_dryrun_compare.md`.
