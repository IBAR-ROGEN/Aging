# MitoCarta3.0 input (Human)

Local workbook is **not** committed (`data/external/` download; gitignored patterns / R6).

| Field | Value |
|-------|-------|
| Official URL used | `https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls` |
| Local path | `data/external/Human.MitoCarta3.0.xls` |
| Downloaded (Asia/Jerusalem) | 2026-12-17T22:56:34+0200 |
| Downloaded (UTC) | 2026-12-17T20:56:34Z (approx; filesystem mtime) |
| Size (bytes) | 10179584 |
| SHA-256 | `e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2` |
| Content-Type (HTTP) | `application/vnd.ms-excel` |
| Content-Length (HTTP) | 10179584 |
| Format | Legacy `.xls` (OLE compound; not `.xlsx`) |

## Official human gene count

Broad Institute MitoCarta3.0 page:

> MitoCarta3.0 is an inventory of **1136** human and 1140 mouse genes…

Source URL:
`https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways`

## Manifest vs official filename

`INPUT_MANIFEST.md` lists `data/external/Human.MitoCarta3.0.xlsx`. The official Broad download (personal.broadinstitute.org listing and the main MitoCarta page) is **`Human.MitoCarta3.0.xls`**. `INPUT_MANIFEST.md` was not edited.

## Readability (lockfile only)

| Reader | In lockfile? | Result on downloaded `.xls` |
|--------|--------------|-----------------------------|
| openpyxl | yes (`>=3.1.5`) | FAIL — does not support old `.xls` |
| xlrd | no | not available (do not install) |

**Sheet names:** not read (see `docs/overnight_stops/X3_STOP.md` and `docs/overnight_stops/Y3_STOP.md`).
**In-file human gene count:** not read.
**Code expectation:** `scripts/mito/mitocarta_panel_overlap.py` defaults to `.xlsx`, sheet `A Human MitoCarta3.0`, columns `Symbol` / `MitoPathways`.

## Y3 converter check (2026-12-17 Asia/Jerusalem)

| Check | Result |
|-------|--------|
| `soffice` / `libreoffice` on PATH | not found |
| `xlrd` in lockfile | absent |
| Converted `.xlsx` | not produced |
| `.xls` SHA-256 | `e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2` |
| `.xlsx` SHA-256 | n/a (no conversion) |

User one-liner (do not run overnight without LibreOffice installed):

```bash
soffice --headless --convert-to xlsx --outdir data/external data/external/Human.MitoCarta3.0.xls
```
