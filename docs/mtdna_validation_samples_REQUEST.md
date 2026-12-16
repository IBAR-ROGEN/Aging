# REQUEST: public mtDNA haplogroup validation samples

**Status:** STOPPED before concordance. No usable on-disk sample table with ≥10 public haplogroup samples was found.

**Overnight check time:** 2026-12-17 Asia/Jerusalem  
**chrM assertion (this session):** from original-checkout FASTA index  
`/Users/mityatoren/code/rogen_aging/data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai`  
line: `chrM	16569	3132390908	70	71` → length **16569** bp.  
Also recorded in gitignored original `outputs/mt_provenance.json` → `chrm_length_assertion.asserted_bp=16569`, `pass=true`.

## Candidate inventory (report each)

| Candidate | Path / source | Present? | Usable as ≥10 public haplogroup validation samples? |
|-----------|---------------|----------|------------------------------------------------------|
| Validation samples CSV (pipeline default) | `data/external/mtdna_validation_samples.csv` (INPUT_MANIFEST.md; `scripts/mtdna/extract_and_call_mtdna.py`) | **absent** (worktree + original) | no |
| NUMT mask | `data/external/mtdna/numt_mask.bed` (`config/mtdna_calling.yaml`) | **absent** | n/a (mask, not samples) |
| MitoCarta 3.0 workbook | `data/external/Human.MitoCarta3.0.xlsx` (`scripts/mito/mitocarta_panel_overlap.py`) | **absent** | no (gene annotation, not haplogroup samples) |
| Prior request note on another branch | `outputs/mtdna_validation_samples_REQUEST.md` on `origin/feature/mtdna-validation-samples` @ `7d9d77d` | yes (other branch) | documents absence; not a sample table |
| Prior provenance (original checkout, gitignored) | `/Users/mityatoren/code/rogen_aging/outputs/mt_provenance.json` | yes | `stopped=true`; `concordance=null`; samples CSV false |
| Haplogroup column search | `rg -l published_haplogroup\|expected_haplogroup` in worktree | hits only scripts/docs/manifest/facts — no sample CSV | no |

Public sample count available for concordance: **0** (< 10). Concordance not run. No controlled-access downloads.

## What must be supplied

Provide `data/external/mtdna_validation_samples.csv` with **at least 10 public rows** and columns required by `scripts/mtdna/extract_and_call_mtdna.py`:

`sample_id,path_or_url,published_haplogroup,source_citation`

(Values must come from public sources; do not invent.)

### Hard constraints

- Public samples only.
- Do not retune `min_depth` / `min_vaf`.
- Reference contig `chrM` length **16569**.
