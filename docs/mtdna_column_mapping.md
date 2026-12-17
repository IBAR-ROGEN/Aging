# mtDNA validation samples — column mapping

**Canonical on-disk / validator schema (U8):**

| Column | Role |
|--------|------|
| `sample_id` | Unique sample identifier |
| `expected_haplogroup` | Published / expected haplogroup |
| `haplogroup_source` | Citation or source for the haplogroup |
| `alignment_accession` | Local path or HTTP(S) URL / accession for the alignment |
| `access` | `public` or `controlled` (concordance allows public only) |

This is the single documented list used by:

- `rogen_aging.mtdna.validation_samples.REQUIRED_COLUMNS`
- `docs/mtdna_validation_samples_REQUEST.md`
- `docs/mtdna/README.md` (aligned to U8)
- `scripts/mtdna/extract_and_call_mtdna.py` after extract-side mapping

## Older names (README / historical extract)

Before U8, docs and earlier extract text used:

| Older name | Maps to (U8) |
|------------|--------------|
| `sample_id` | `sample_id` (unchanged) |
| `path_or_url` | `alignment_accession` |
| `published_haplogroup` | `expected_haplogroup` |
| `source_citation` | `haplogroup_source` |

There was no `access` column in the older four-column list. `access` is required by the U8 validator and is **not** invented on the extract side.

## Where mapping happens

| Layer | Behavior |
|-------|----------|
| Validator (`validation_samples.py`) | U8 names only; no alias rename |
| Extract (`extract_and_call_mtdna.py`) | `map_legacy_sample_columns` renames older headers → U8 **before** the concordance gate |

Do not edit the validator to accept older names.
