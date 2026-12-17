# Y3 STOP — MitoCarta convert without new deps

## Machine check

| Tool / package | Result |
|----------------|--------|
| `soffice` | not found (`which soffice`) |
| `libreoffice` | not found (`which libreoffice`) |
| `xlrd` in `uv.lock` / `pyproject.toml` | **absent** |
| `openpyxl` in lockfile | present (`>=3.1.5`); cannot read legacy `.xls` |

No installs performed (R7: no new Python dependency; no system packages).

## Local `.xls` (gitignored; not committed)

| Field | Value |
|-------|-------|
| Path | `data/external/Human.MitoCarta3.0.xls` |
| SHA-256 | `e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2` |
| Size (bytes) | 10179584 |
| Format | OLE Compound Document (legacy Excel `.xls`) |

Official Broad human gene count remains **1136** (page citation in `docs/mitocarta_input.md`). Sheet names and in-file gene row counts were **not** read.

## Exact one-line command for the user

```bash
soffice --headless --convert-to xlsx --outdir data/external data/external/Human.MitoCarta3.0.xls
```

After that conversion (LibreOffice/OpenOffice on the user's machine), re-run openpyxl sheet + `Symbol` row count vs 1136; keep both SHA-256 values in `docs/mitocarta_input.md`. Do not add `xlrd` unless the project explicitly approves a lockfile change.
