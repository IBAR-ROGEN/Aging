# REQUEST: public mtDNA haplogroup validation samples

**Status:** STOPPED before concordance. No usable on-disk sample table was found.

**chrM assertion:** `chrM` length **16569** bp (public GRCh38 no-alt analysis-set `.fai` line `chrM	16569	…` from NCBI `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai`). Pipeline HaploGrep VCF header also hardcodes `length=16569`.

**Missing expected inputs (this checkout):**

- `data/mtdna_validation_samples.csv` (assignment path) — absent
- `data/external/mtdna_validation_samples.csv` (pipeline default in `scripts/mtdna/extract_and_call_mtdna.py`) — absent
- `outputs/mt_provenance.json` — absent here (prior Dec note said a local stop provenance existed; it is gitignored and not present on this VM)

## What must be supplied

Provide a CSV at `data/mtdna_validation_samples.csv` with **at least 10 public rows** and these columns:

| Column | Requirement |
|--------|-------------|
| `sample_id` | Stable public sample identifier |
| `expected_haplogroup` | Published haplogroup for that sample (do not invent) |
| `haplogroup_source` | Citation, DOI, or URL that states the haplogroup |
| `alignment_accession` | Public BAM/CRAM/SRA/ENA accession or HTTPS URL for GRCh38 reads/alignment with contig `chrM` |
| `access` | Must be `public` (controlled-access rows must not be included) |

### Pipeline compatibility note

`scripts/mtdna/extract_and_call_mtdna.py` currently expects:

`sample_id,path_or_url,published_haplogroup,source_citation`

When the validation CSV is supplied, either map those fields into the script’s columns or update the loader — without inventing haplogroups, sample IDs, or accessions.

### Hard constraints

- Public samples only; do not download controlled-access data.
- Do not tune `min_depth` / `min_vaf` or drop discordant samples to improve concordance.
- Reference contig must be `chrM` with length **16569**.

## Inventory summary (no usable source)

Searched repo tables under paths named in `INPUT_MANIFEST.md` plus `data/`, `analysis/`, `outputs/`, `docs/`, `test_data/`, `synthetic/`, `results/`. **Zero files** list samples with both a known haplogroup and a citation plus an alignment/read accession.

Near-misses and non-sources are listed in the worker inventory report.
