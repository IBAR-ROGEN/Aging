#!/usr/bin/env python3
"""Re-implementation: merge per-haplotype bedMethyl into one genome-ordered file.

Label: this is a **re-implementation** of the missing-source workflow previously
carried by ``scripts/clock/pool_wf_mods_bedmethyl.py`` (recovered from git on
``origin/chore/sept-followup-to-main`` @ ``82623fd``). It is not a decompile of
``.pyc``.

Contig order is selected with ``--contig-order``:

* ``lexicographic`` (default): same plain-text contig rank as the recovered
  script (``chr1``, ``chr10``, …). Inputs must already be in that order.
* ``fai``: order from a FASTA ``.fai``. Inputs must already be in that order.

Inputs are **never** re-sorted. The first out-of-order key raises loudly.

Merged coverage at a site×code is the **sum** of haplotype ``N_valid`` values.
Percentages are recomputed from summed counts; they are never averaged.
No thresholds are changed.

QC JSON records: contig-order mode, chromosome-order check (vs planned order),
totals check (mismatch counts must be 0 on a correct merge), and CpG count
per chromosome.
"""

from __future__ import annotations

import gzip
import heapq
import json
from collections.abc import Iterator
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Any, TextIO

import typer

KEEP_CODES = frozenset({"m", "h"})
SUM_INDEXES = (9, 11, 12, 13, 14, 15, 16, 17)

# Same allowed set / lexicographic rank as pool_wf_mods_bedmethyl.py.
ALLOWED_LEX = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
LEX_ORDER = sorted(ALLOWED_LEX)


class ContigOrder(StrEnum):
    lexicographic = "lexicographic"
    fai = "fai"


@dataclass(frozen=True)
class BedRow:
    chrom: str
    start: int
    code: str
    fields: list[str]


def load_fai_order(fai: Path) -> list[str]:
    order: list[str] = []
    for line in fai.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        order.append(line.split("\t", 1)[0])
    if not order:
        raise RuntimeError(f"empty fai: {fai}")
    return order


def resolve_contig_order(
    contig_order: ContigOrder, fai: Path | None
) -> tuple[list[str], dict[str, int]]:
    if contig_order is ContigOrder.lexicographic:
        order = list(LEX_ORDER)
        return order, {c: i for i, c in enumerate(order)}
    if fai is None:
        raise RuntimeError("--fai is required when --contig-order=fai")
    order = load_fai_order(fai)
    return order, {c: i for i, c in enumerate(order)}


def _open_text(path: Path) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def iter_sorted_rows(
    path: Path, chrom_rank: dict[str, int]
) -> Iterator[tuple[tuple[int, int, str], BedRow]]:
    last: tuple[int, int, str] | None = None
    with _open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 18:
                raise RuntimeError(f"expected >=18 columns in {path}, got {len(fields)}")
            chrom, start_s, code, strand = fields[0], fields[1], fields[3], fields[5]
            if code not in KEEP_CODES:
                continue
            if chrom not in chrom_rank:
                continue
            if strand != ".":
                raise RuntimeError(f"strand is {strand!r}, need '.' in {path}")
            start = int(start_s)
            key = (chrom_rank[chrom], start, code)
            if last is not None and key < last:
                raise RuntimeError(f"not sorted in {path}: {key} after {last}")
            last = key
            yield key, BedRow(chrom=chrom, start=start, code=code, fields=fields)


def merge_haplotypes(
    inputs: list[Path],
    out_bed: Path,
    out_qc: Path,
    *,
    contig_order: ContigOrder = ContigOrder.lexicographic,
    fai: Path | None = None,
) -> dict[str, Any]:
    planned_order, chrom_rank = resolve_contig_order(contig_order, fai)
    streams = [iter_sorted_rows(path, chrom_rank) for path in inputs]
    merged = heapq.merge(*streams, key=lambda item: item[0])

    sums_out: dict[int, int] = {}
    cur_key: tuple[int, int, str] | None = None
    cur_fields: list[str] | None = None
    rows_out = 0
    cpg_sites: dict[str, set[int]] = {}
    emitted_contigs: list[str] = []

    def flush(handle: TextIO) -> None:
        nonlocal rows_out
        assert cur_key is not None and cur_fields is not None
        n_valid = sums_out[9]
        n_mod = sums_out[11]
        if n_valid <= 0:
            raise RuntimeError(f"zero valid coverage at {cur_key}")
        # Match recovered pool_wf_mods_bedmethyl.py column assembly for
        # lexicographic mode so outputs can be compared byte-for-byte.
        if contig_order is ContigOrder.lexicographic:
            out_fields = [
                cur_fields[0],
                cur_fields[1],
                cur_fields[2],
                cur_fields[3],
                str(n_valid),
                ".",
                cur_fields[1],
                cur_fields[2],
                "255,0,0",
                str(n_valid),
                f"{100.0 * n_mod / n_valid:.2f}",
                str(n_mod),
                str(sums_out[12]),
                str(sums_out[13]),
                str(sums_out[14]),
                str(sums_out[15]),
                str(sums_out[16]),
                str(sums_out[17]),
            ]
        else:
            out_fields = list(cur_fields)
            out_fields[4] = str(n_valid)
            out_fields[5] = "."
            out_fields[9] = str(n_valid)
            out_fields[10] = f"{100.0 * n_mod / n_valid:.2f}"
            for idx in SUM_INDEXES:
                if idx == 9:
                    continue
                out_fields[idx] = str(sums_out[idx])
        handle.write("\t".join(out_fields) + "\n")
        rows_out += 1
        chrom = out_fields[0]
        start = int(out_fields[1])
        cpg_sites.setdefault(chrom, set()).add(start)
        if not emitted_contigs or emitted_contigs[-1] != chrom:
            emitted_contigs.append(chrom)

    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_bed, "wt", encoding="utf-8") as handle:
        for key, row in merged:
            if key != cur_key:
                if cur_key is not None:
                    flush(handle)
                cur_key = key
                cur_fields = list(row.fields)
                sums_out = {i: 0 for i in SUM_INDEXES}
            for i in SUM_INDEXES:
                sums_out[i] += int(row.fields[i])
        if cur_key is not None:
            flush(handle)

    planned = [c for c in planned_order if c in cpg_sites]
    order_ok = emitted_contigs == planned
    cpg_count = {c: len(cpg_sites[c]) for c in emitted_contigs}
    coverage_mismatch = _coverage_mismatch_count(inputs, out_bed, chrom_rank)

    qc: dict[str, Any] = {
        "script": "scripts/clock/pool_bedmethyl_haplotypes.py",
        "label": (
            "re-implementation of pool_wf_mods_bedmethyl workflow; "
            f"contig_order={contig_order.value}"
        ),
        "contig_order": contig_order.value,
        "inputs": [str(p) for p in inputs],
        "fai": str(fai) if fai is not None else None,
        "merged_bedmethyl": str(out_bed),
        "chromosome_order_matches_planned": order_ok,
        "chromosome_order_matches_fai": (order_ok if contig_order is ContigOrder.fai else None),
        "emitted_contig_order": emitted_contigs,
        "planned_contig_order_of_emitted": planned,
        "cpg_count_per_chromosome": cpg_count,
        "rows_out": rows_out,
        "totals_check": {
            "definition": (
                "Merged N_valid for each (chrom, start, code) equals the sum of "
                "haplotype N_valid values at that key. Fractions are not averaged."
            ),
            "coverage_mismatch_count": coverage_mismatch,
        },
    }
    out_qc.parent.mkdir(parents=True, exist_ok=True)
    out_qc.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    return qc


def _coverage_mismatch_count(inputs: list[Path], merged: Path, chrom_rank: dict[str, int]) -> int:
    expected: dict[tuple[str, int, str], int] = {}
    for path in inputs:
        for _key, row in iter_sorted_rows(path, chrom_rank):
            site = (row.chrom, row.start, row.code)
            expected[site] = expected.get(site, 0) + int(row.fields[9])
    mismatches = 0
    with _open_text(merged) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            site = (fields[0], int(fields[1]), fields[3])
            got = int(fields[9])
            if expected.get(site, -1) != got:
                mismatches += 1
    return mismatches


app = typer.Typer(add_completion=False, no_args_is_help=True)


@app.command()
def main(
    inputs: list[Path] = typer.Argument(..., help="Haplotype bedMethyl files"),
    out: Path = typer.Option(..., "--out", help="Merged .bedmethyl.gz"),
    qc: Path = typer.Option(..., "--qc", help="QC JSON path"),
    contig_order: ContigOrder = typer.Option(
        ContigOrder.lexicographic,
        "--contig-order",
        help="lexicographic (default, recovered-script order) or fai",
    ),
    fai: Path | None = typer.Option(
        None,
        "--fai",
        help="FASTA .fai for contig order (required when --contig-order=fai)",
    ),
) -> None:
    """Merge haplotype bedMethyl files; default contig order is lexicographic."""
    for path in inputs:
        if not path.is_file():
            raise typer.BadParameter(f"missing input {path}")
    if contig_order is ContigOrder.fai:
        if fai is None:
            raise typer.BadParameter("--fai is required when --contig-order=fai")
        if not fai.is_file():
            raise typer.BadParameter(f"missing fai {fai}")
    elif fai is not None and not fai.is_file():
        raise typer.BadParameter(f"missing fai {fai}")
    result = merge_haplotypes(
        inputs,
        out,
        qc,
        contig_order=contig_order,
        fai=fai,
    )
    typer.echo(json.dumps({"rows_out": result["rows_out"], "qc": str(qc)}))


if __name__ == "__main__":
    app()
