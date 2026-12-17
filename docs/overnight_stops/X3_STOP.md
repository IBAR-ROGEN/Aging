# X3 STOP — MitoCarta workbook readability

## What succeeded

- Downloaded official file from the URL named in the overnight brief:
  `https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls`
- Destination (gitignored): `data/external/Human.MitoCarta3.0.xls`
- Size: **10179584** bytes
- SHA-256: **e6ada0ae8dcd5447a5efb6f77c69a1c10b1ffa66521540a1e81b92c61e5505f2**
- OLE magic `\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1` (legacy BIFF `.xls`, not OOXML)
- Official Broad page states **1136** human MitoCarta genes
  (`https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways`)
- `INPUT_MANIFEST.md` names `.xlsx`; official artifact is `.xls` (manifest not edited)

## What stopped

Lockfile Excel reader is **openpyxl** (`pyproject.toml` / `uv.lock`). openpyxl refused the file:

`InvalidFileException: openpyxl does not support the old .xls file format, please use xlrd…`

pandas with engines `openpyxl`, `xlrd`, `calamine`, `odf` all failed; **xlrd is not in the lockfile**. Per overnight rule: do not install packages. Sheet names and in-file human gene count were **not** read from the workbook.

## Not done

- Compare sheet names + in-file gene count to official 1136 (blocked on reader)
- Run `scripts/mito/mitocarta_panel_overlap.py` (expects `.xlsx` path and a readable workbook)

Provenance without the binary: `docs/mitocarta_input.md`. Local non-committed note: `data/external/PROVENANCE.md`.
