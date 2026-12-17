# Allele-direction evidence packets

Prepare-only PubMed candidate packets for the 47-variant longevity panel. These
files support later human curation. They do **not** fill
`longevity_associated_allele`, `comparison`, or `source_pmid` in
`data/curation/longevity_allele_direction.csv`.

## Script

```bash
uv run python scripts/curation/build_allele_direction_packets.py
```

Inputs:

- `data/processed/variants_47_input_v2.csv` (must be exactly 47 rows)
- `data/curation/longevity_allele_direction.csv` (must already exist with the
  same 47 rsIDs; allele/direction/PMID columns must stay empty)

Outputs (gitignored under `outputs/`):

- `outputs/allele_direction_packets/<rsid>.md` — candidate papers with PMID,
  year, journal, title, and one sentence that contains the rsID
- `outputs/allele_direction_packets/index.csv` — one row per panel rsID with
  `n_candidate_papers`, `pmids`, `status`, `strand_flag`
- `outputs/allele_direction_packets/run_provenance.json`

## Status values

| status | Meaning |
|--------|---------|
| `has_candidates` | ≥1 PubMed record retained after title/abstract rsID check |
| `no_candidates_found` | Search and fetch succeeded; zero retained records |
| `lookup_failed` | Network/HTTP/parse failure (never recorded as no candidates) |

`strand_flag=needs_human_strand_check` marks multi-allelic alt fields and A/T
or C/G palindromes. Strand is never inferred from allele letters.

## PubMed policy

- Public NCBI E-utilities (`esearch` + `efetch`)
- ≤3 requests/second
- `tool=rogen-aging-allele-direction-packets`
- `email=mitya@rogen.ai` (project author email already in `pyproject.toml`)

## Tests

```bash
uv run pytest -q tests/test_allele_direction_packets.py
```

Mocks only; no live PubMed calls in CI.
