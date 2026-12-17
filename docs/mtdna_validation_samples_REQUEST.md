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

Provide `data/external/mtdna_validation_samples.csv` with **at least 10 public rows** and columns:

`sample_id,expected_haplogroup,haplogroup_source,alignment_accession,access`

(Values must come from public sources; do not invent. Do not create a placeholder file with synthetic accessions in the repo.)

### Hard constraints

- Public samples only (`access=public`); `controlled` rows are rejected.
- Do not retune `min_depth` / `min_vaf`.
- Reference contig `chrM` length **16569**.

## How I will check your file

Automated gate (package + CLI; no real samples file in this overnight branch):

1. `uv run validate_mtdna_samples --samples data/external/mtdna_validation_samples.csv`
   (or `uv run python -m rogen_aging.cli.validate_mtdna_samples`).
2. Validator module: `rogen_aging.mtdna.validation_samples.validate_mtdna_validation_samples`.
3. Checks that must pass:
   - file exists at the path above
   - required columns present (exact names listed above)
   - no empty cells in those columns
   - unique `sample_id`
   - `access` is only `public` or `controlled`
   - **zero** `access=controlled` rows
   - at least **10** `access=public` rows
4. Concordance (`scripts/mtdna/extract_and_call_mtdna.py` via `load_samples` →
   `require_for_concordance`) **refuses** when the file is absent or fails the
   rules above (including `<10` public rows).
5. Unit coverage: `tests/test_mtdna_validation_samples.py` (synthetic fixtures only;
   identifiers like `SYNTH_ACC_01` are not real accessions).
