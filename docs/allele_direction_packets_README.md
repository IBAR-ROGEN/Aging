# Allele-direction evidence packets

Prepare-only literature / secondary leads for the 47-variant longevity panel.
These files support later human curation. They do **not** fill
`longevity_associated_allele`, `comparison`, or `source_pmid` in
`data/curation/longevity_allele_direction.csv` (R14).

## Scripts

```bash
# Pass 1 — PubMed candidates (title/abstract rsID filter)
uv run python scripts/curation/build_allele_direction_packets.py

# Pass 2 — Europe PMC OA + GWAS Catalog v2 secondary leads
uv run python scripts/curation/enrich_allele_direction_leads.py
```

Inputs:

- `data/processed/variants_47_input_v2.csv` (must be exactly 47 rows)
- `data/curation/longevity_allele_direction.csv` (must already exist with the
  same 47 rsIDs; allele/direction/PMID columns must stay empty)
- Pass 2 also requires an existing `outputs/allele_direction_packets/index.csv`

Outputs (gitignored under `outputs/`):

- `outputs/allele_direction_packets/<rsid>.md` — PubMed candidates plus secondary
  Europe PMC / GWAS Catalog lead sections
- `outputs/allele_direction_packets/index.csv` — one row per panel rsID with
  `n_candidate_papers`, `pmids`, `status`, `strand_flag`,
  `n_europepmc_leads`, `n_gwas_catalog_leads`, `lead_status`
- `outputs/allele_direction_packets/run_provenance.json` (pass 1)
- `outputs/allele_direction_packets/leads_run_provenance.json` (pass 2)

## Status values

| status (PubMed pass) | Meaning |
|--------|---------|
| `has_candidates` | ≥1 PubMed record retained after title/abstract rsID check |
| `no_candidates_found` | Search and fetch succeeded; zero retained records |
| `lookup_failed` | Network/HTTP/parse failure (never recorded as no candidates) |

| lead_status (pass 2) | Meaning |
|--------|---------|
| `has_leads` | ≥1 lead from PubMed candidates and/or Europe PMC and/or GWAS Catalog |
| `no_leads_found` | All lookups succeeded; zero leads from all three sources |
| `lookup_failed` | Europe PMC and/or GWAS Catalog request failed (never recorded as no leads) |

`strand_flag=needs_human_strand_check` marks multi-allelic alt fields and A/T
or C/G palindromes. Strand is never inferred from allele letters.

## R14 / secondary sources

- Allele, studied allele, and direction are **never** filled by these scripts.
- GWAS Catalog `snp_effect_allele` / `effect_allele` values are stored only as
  labelled leads: **secondary source, not an original-publication value**.
- Europe PMC OA records are literature leads for a human. The original
  publication remains the sole source of truth.

## PubMed policy (pass 1)

- Public NCBI E-utilities (`esearch` + `efetch`)
- ≤3 requests/second
- `tool=rogen-aging-allele-direction-packets`
- `email=mitya@rogen.ai` (project author email already in `pyproject.toml`)

## Europe PMC + GWAS Catalog policy (pass 2)

- Europe PMC REST search (`OPEN_ACCESS:Y`), ≤3 requests/second; OA fullTextXML
  checked for a small cap of non-title/abstract hits per variant
- GWAS Catalog REST API **v2** `GET /v2/associations?rs_id=…`
  (`https://www.ebi.ac.uk/gwas/rest/api/v2/associations`)

## Tests

```bash
uv run pytest -q tests/test_allele_direction_packets.py tests/test_allele_direction_leads.py
```

Mocks only; no live PubMed / Europe PMC / GWAS Catalog calls in CI.
