#!/usr/bin/env python3
"""Build a tiny local bgzip+tabix sumstats fixture for EqtlTabixClient unit tests."""

from __future__ import annotations

from pathlib import Path

import pysam

HEADER = (
    "molecular_trait_id\tchromosome\tposition\tref\talt\tvariant\tma_samples\t"
    "maf\tpvalue\tbeta\tse\ttype\tac\tan\tr2\tmolecular_trait_object_id\t"
    "gene_id\tmedian_tpm\trsid"
)

# Two alleles at one site + one other-allele decoy + one off-contig decoy.
ROWS = [
    # Matching panel A/G at 1:100 — significant-ish p
    "ENSG00000000001\t1\t100\tA\tG\tchr1_100_A_G\t10\t0.1\t1e-6\t0.5\t0.05\tSNP\t"
    "20\t100\t1.0\tENSG00000000001\tENSG00000000001\t5.0\trsTEST",
    # Same site, flipped alleles still match set {A,G}
    "ENSG00000000002\t1\t100\tG\tA\tchr1_100_G_A\t8\t0.2\t0.2\t-0.1\t0.08\tSNP\t"
    "16\t100\t1.0\tENSG00000000002\tENSG00000000002\t3.0\trsTEST",
    # Wrong allele at same position — should not match panel A/G
    "ENSG00000000003\t1\t100\tA\tT\tchr1_100_A_T\t5\t0.05\t1e-8\t0.9\t0.1\tSNP\t"
    "10\t100\t1.0\tENSG00000000003\tENSG00000000003\t1.0\trsOTHER",
    # Different position
    "ENSG00000000004\t1\t200\tA\tG\tchr1_200_A_G\t10\t0.1\t1e-4\t0.25\t0.05\tSNP\t"
    "20\t100\t1.0\tENSG00000000004\tENSG00000000004\t2.0\trsELSE",
]


def build(out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    plain = out_dir / "fixture.all.tsv"
    plain.write_text(HEADER + "\n" + "\n".join(ROWS) + "\n", encoding="utf-8")
    gz = out_dir / "fixture.all.tsv.gz"
    if gz.is_file():
        gz.unlink()
    tbi = Path(str(gz) + ".tbi")
    if tbi.is_file():
        tbi.unlink()
    pysam.tabix_compress(str(plain), str(gz), force=True)
    pysam.tabix_index(
        str(gz),
        seq_col=1,
        start_col=2,
        end_col=2,
        meta_char="#",
        line_skip=1,
        force=True,
        zerobased=False,
    )
    (out_dir / "header.txt").write_text(HEADER + "\n", encoding="utf-8")
    return gz


if __name__ == "__main__":
    target = Path(__file__).resolve().parent
    path = build(target)
    print(path)
