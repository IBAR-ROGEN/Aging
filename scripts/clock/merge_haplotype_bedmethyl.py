#!/usr/bin/env python3
"""Sum public HG002 haplotype bedMethyl files into one reference-ordered file.

``sum_haplotype_bedmethyl`` adds ``n_valid``, ``n_5mc``, and ``n_5hmc``.
Fractions are not averaged. Contig order is read from the FASTA index.
A CpG's coverage in one haplotype is the maximum ``N_valid`` on the ``m``
and ``h`` rows at that 0-based start.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import polars as pl
import typer

from rogen_aging.config.loader import find_repo_root

REPO_ROOT = find_repo_root()
DEFAULT_DIR = REPO_ROOT / "data" / "dryrun" / "ont_vs_bisulfite"
DEFAULT_FAI = (
    REPO_ROOT
    / "data"
    / "dryrun"
    / "reference"
    / "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai"
)
DEFAULT_OUTPUT = DEFAULT_DIR / "SAMPLE.wf_mods.merged.bedmethyl.gz"
DEFAULT_QC = REPO_ROOT / "outputs" / "merge_qc.json"
HELPER_PATH = REPO_ROOT / "scripts" / "clock" / "ont_clock_site_coverage.py"

# modkit bedMethyl, 0-based. Column 9 is N_valid. Columns 11-17 are the
# integer count block starting at N_mod (the percentage sits at column 10).
N_VALID_INDEX = 9
COUNT_TAIL_INDEXES = (11, 12, 13, 14, 15, 16, 17)
KEEP_CODES = ("m", "h")
COUNT_COLUMNS = ("n_valid", "n_5mc", "n_5hmc")
EXTRA_COLUMNS = (
    "m_n_canon",
    "m_n_other",
    "m_n_del",
    "m_n_fail",
    "m_n_diff",
    "m_n_nocall",
    "h_n_canon",
    "h_n_other",
    "h_n_del",
    "h_n_fail",
    "h_n_diff",
    "h_n_nocall",
)

app = typer.Typer(add_completion=False, no_args_is_help=True)


def _load_helper() -> Any:
    spec = importlib.util.spec_from_file_location("ont_clock_site_coverage", HELPER_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {HELPER_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["ont_clock_site_coverage"] = module
    spec.loader.exec_module(module)
    return module


def read_fai_order(path: Path) -> list[str]:
    """Return contig names in FASTA index order."""
    if not path.is_file():
        raise FileNotFoundError(f"missing chromosome-order FASTA index: {path}")
    order: list[str] = []
    seen: set[str] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        name = line.split("\t", 1)[0]
        if name in seen:
            raise ValueError(f"duplicate contig in FASTA index: {name}")
        seen.add(name)
        order.append(name)
    if not order:
        raise ValueError(f"FASTA index has no contigs: {path}")
    return order


def independent_sum(parts: list[pl.DataFrame]) -> pl.DataFrame:
    """Add coverage by a full join. This is not ``group_by``.

    Missing haplotypes contribute 0. The result is one row per CpG in the union.
    """
    if not parts:
        raise ValueError("no haplotype tables to add")
    acc = parts[0].select(["chrom", "start", *COUNT_COLUMNS])
    for part in parts[1:]:
        right = part.select(["chrom", "start", *COUNT_COLUMNS])
        joined = acc.join(right, on=["chrom", "start"], how="full", coalesce=True)
        acc = joined.select(
            [
                pl.col("chrom"),
                pl.col("start"),
                (pl.col("n_valid").fill_null(0) + pl.col("n_valid_right").fill_null(0)).alias(
                    "n_valid"
                ),
                (pl.col("n_5mc").fill_null(0) + pl.col("n_5mc_right").fill_null(0)).alias("n_5mc"),
                (pl.col("n_5hmc").fill_null(0) + pl.col("n_5hmc_right").fill_null(0)).alias(
                    "n_5hmc"
                ),
            ]
        )
    return acc


def _mismatch_count(left: pl.DataFrame, right: pl.DataFrame, column: str) -> int:
    joined = left.select(["chrom", "start", column]).join(
        right.select(["chrom", "start", column]),
        on=["chrom", "start"],
        how="full",
        coalesce=True,
        suffix="_right",
    )
    both = joined.filter(pl.col(column).is_not_null() & pl.col(f"{column}_right").is_not_null())
    value_mismatch = both.filter(pl.col(column) != pl.col(f"{column}_right")).height
    missing = joined.height - both.height
    return int(value_mismatch + missing)


def _self_check(sum_haplotype_bedmethyl: Any) -> None:
    left = pl.DataFrame(
        {
            "chrom": ["chr1"],
            "start": [10],
            "n_valid": [5],
            "n_5mc": [1],
            "n_5hmc": [2],
        }
    )
    right = pl.DataFrame(
        {
            "chrom": ["chr1", "chr1"],
            "start": [10, 11],
            "n_valid": [7, 3],
            "n_5mc": [4, 0],
            "n_5hmc": [1, 1],
        }
    )
    summed = sum_haplotype_bedmethyl([left, right])
    added = independent_sum([left, right])
    for column in COUNT_COLUMNS:
        if _mismatch_count(summed, added, column) != 0:
            raise AssertionError(f"self-check failed for {column}")
    shared = summed.filter(pl.col("start") == 10)
    if int(shared["n_valid"][0]) != 12 or int(shared["n_5mc"][0]) != 5:
        raise AssertionError("self-check did not sum counts")


def _empty_slot(end: int) -> list[int]:
    # end, flags, 8 m counts, 8 h counts
    return [end, 0, *([0] * 16)]


def _absorb_row(
    sites: dict[int, list[int]],
    *,
    start: int,
    end: int,
    code: str,
    values: list[int],
) -> None:
    slot = sites.get(start)
    if slot is None:
        slot = _empty_slot(end)
        sites[start] = slot
    bit = 1 if code == "m" else 2
    if slot[1] & bit:
        raise ValueError(f"duplicate {code} row at start {start}")
    slot[1] |= bit
    base = 2 if code == "m" else 10
    # N_valid is a max. The other count columns are sums (one row, so a copy).
    if values[0] > slot[base]:
        slot[base] = values[0]
    for offset, value in enumerate(values[1:], start=1):
        slot[base + offset] += value


def _frame_from_sites(chrom: str, sites: dict[int, list[int]]) -> pl.DataFrame:
    start_col: list[int] = []
    end_col: list[int] = []
    n_valid: list[int] = []
    n_5mc: list[int] = []
    n_5hmc: list[int] = []
    extra: dict[str, list[int]] = {name: [] for name in EXTRA_COLUMNS}
    m_valid_ne_h = 0
    end_ne_start_plus_one = 0
    for start in sorted(sites):
        slot = sites[start]
        end = slot[0]
        m_counts = slot[2:10]
        h_counts = slot[10:18]
        both = (slot[1] & 1) != 0 and (slot[1] & 2) != 0
        if both and m_counts[0] != h_counts[0]:
            m_valid_ne_h += 1
        if end != start + 1:
            end_ne_start_plus_one += 1
        start_col.append(start)
        end_col.append(end)
        n_valid.append(m_counts[0] if m_counts[0] >= h_counts[0] else h_counts[0])
        n_5mc.append(m_counts[1])
        n_5hmc.append(h_counts[1])
        tail_m = m_counts[2:8]
        tail_h = h_counts[2:8]
        for name, value in zip(EXTRA_COLUMNS[:6], tail_m, strict=True):
            extra[name].append(value)
        for name, value in zip(EXTRA_COLUMNS[6:], tail_h, strict=True):
            extra[name].append(value)
    frame = pl.DataFrame(
        {
            "start": pl.Series("start", start_col, dtype=pl.Int64),
            "end": pl.Series("end", end_col, dtype=pl.Int64),
            "n_valid": pl.Series("n_valid", n_valid, dtype=pl.Int64),
            "n_5mc": pl.Series("n_5mc", n_5mc, dtype=pl.Int64),
            "n_5hmc": pl.Series("n_5hmc", n_5hmc, dtype=pl.Int64),
            **{name: pl.Series(name, values, dtype=pl.Int64) for name, values in extra.items()},
        }
    ).with_columns(pl.lit(chrom).alias("chrom"))
    frame = frame.with_columns(
        [
            pl.lit(m_valid_ne_h).alias("_m_valid_ne_h"),
            pl.lit(end_ne_start_plus_one).alias("_end_ne_start_plus_one"),
        ]
    )
    return frame


def pivot_haplotype(path: Path, dest_dir: Path) -> dict[str, Any]:
    """Write one parquet per contig with per-CpG m/h counts for ``path``."""
    if not path.is_file():
        raise FileNotFoundError(f"missing haplotype bedMethyl: {path}")
    dest_dir.mkdir(parents=True, exist_ok=True)
    sites: dict[int, list[int]] = {}
    order: list[str] = []
    seen: set[str] = set()
    chrom: str | None = None
    prev_start: int | None = None
    decreases = 0
    n_rows = 0
    skipped_other_code = 0
    m_valid_ne_h = 0
    end_ne_start_plus_one = 0
    site_counts: dict[str, int] = {}

    def flush(current: str) -> None:
        nonlocal m_valid_ne_h, end_ne_start_plus_one
        if not sites:
            site_counts[current] = 0
            return
        frame = _frame_from_sites(current, sites)
        m_valid_ne_h += int(frame["_m_valid_ne_h"][0])
        end_ne_start_plus_one += int(frame["_end_ne_start_plus_one"][0])
        out = frame.drop(["_m_valid_ne_h", "_end_ne_start_plus_one"])
        out.write_parquet(dest_dir / f"{current}.parquet", compression="zstd")
        site_counts[current] = out.height
        sites.clear()
        typer.echo(f"  {path.name} {current} cpgs={out.height}")

    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for line_number, line in enumerate(handle, start=1):
            text = line.rstrip("\n")
            if text == "":
                continue
            fields = text.split("\t")
            if len(fields) != 18:
                raise ValueError(
                    f"{path.name} line {line_number} has {len(fields)} fields; expected 18"
                )
            row_chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            code = fields[3]
            n_rows += 1
            if n_rows % 5_000_000 == 0:
                typer.echo(f"  {path.name} rows={n_rows} contig={row_chrom}")
            if chrom is None:
                chrom = row_chrom
                order.append(row_chrom)
                seen.add(row_chrom)
            elif row_chrom != chrom:
                if row_chrom in seen:
                    raise ValueError(f"{path.name} contig {row_chrom} is not contiguous")
                flush(chrom)
                chrom = row_chrom
                order.append(row_chrom)
                seen.add(row_chrom)
                prev_start = None
            if prev_start is not None and start < prev_start:
                decreases += 1
            prev_start = start
            if code not in KEEP_CODES:
                skipped_other_code += 1
                continue
            values = [int(fields[N_VALID_INDEX])]
            values.extend(int(fields[index]) for index in COUNT_TAIL_INDEXES)
            try:
                _absorb_row(sites, start=start, end=end, code=code, values=values)
            except ValueError as exc:
                raise ValueError(f"{path.name} {row_chrom}: {exc}") from exc
    if chrom is not None:
        flush(chrom)
    return {
        "path": _repo_rel(path),
        "n_rows": n_rows,
        "skipped_other_code": skipped_other_code,
        "decreases_within_contig": decreases,
        "m_valid_ne_h": m_valid_ne_h,
        "end_ne_start_plus_one": end_ne_start_plus_one,
        "contig_order": order,
        "cpg_count_per_chromosome": site_counts,
    }


def _percent(n_mod: int, n_valid: int) -> str:
    if n_valid <= 0:
        return "0.00"
    return f"{(100.0 * n_mod / n_valid):.2f}"


def _bedmethyl_line(
    *,
    chrom: str,
    start: int,
    end: int,
    code: str,
    n_valid: int,
    n_mod: int,
    tail: list[int],
) -> str:
    fields = [
        chrom,
        str(start),
        str(end),
        code,
        str(n_valid),
        ".",
        str(start),
        str(end),
        "255,0,0",
        str(n_valid),
        _percent(n_mod, n_valid),
        str(n_mod),
        *(str(value) for value in tail),
    ]
    return "\t".join(fields) + "\n"


def _write_chrom(
    handle: gzip.GzipFile,
    summed: pl.DataFrame,
    extras: pl.DataFrame,
) -> int:
    merged = summed.join(extras, on=["chrom", "start"], how="inner").sort("start")
    if merged.height != summed.height:
        raise RuntimeError(
            f"extra-count join dropped CpGs: summed={summed.height} joined={merged.height}"
        )
    n_written = 0
    for row in merged.iter_rows(named=True):
        chrom = str(row["chrom"])
        start = int(row["start"])
        end = int(row["end"])
        n_valid = int(row["n_valid"])
        m_tail = [int(row[name]) for name in EXTRA_COLUMNS[:6]]
        h_tail = [int(row[name]) for name in EXTRA_COLUMNS[6:]]
        handle.write(
            _bedmethyl_line(
                chrom=chrom,
                start=start,
                end=end,
                code="h",
                n_valid=n_valid,
                n_mod=int(row["n_5hmc"]),
                tail=h_tail,
            ).encode("utf-8")
        )
        handle.write(
            _bedmethyl_line(
                chrom=chrom,
                start=start,
                end=end,
                code="m",
                n_valid=n_valid,
                n_mod=int(row["n_5mc"]),
                tail=m_tail,
            ).encode("utf-8")
        )
        n_written += 1
    return n_written


def _sum_extras(parts: list[pl.DataFrame]) -> pl.DataFrame:
    stacked = pl.concat(
        [part.select(["chrom", "start", "end", *EXTRA_COLUMNS]) for part in parts],
        how="vertical",
    )
    return stacked.group_by(["chrom", "start"]).agg(
        [pl.col("end").min(), *(pl.col(name).sum() for name in EXTRA_COLUMNS)]
    )


def parse_merged_contig(rows: list[list[str]]) -> pl.DataFrame:
    """Pivot merged bedMethyl rows for one contig back to count columns."""
    per_start: dict[int, list[int]] = {}
    for fields in rows:
        start = int(fields[1])
        code = fields[3]
        if code not in KEEP_CODES:
            continue
        n_valid = int(fields[N_VALID_INDEX])
        n_mod = int(fields[11])
        slot = per_start.get(start)
        if slot is None:
            slot = [0, 0, 0]
            per_start[start] = slot
        if n_valid > slot[0]:
            slot[0] = n_valid
        if code == "m":
            slot[1] += n_mod
        else:
            slot[2] += n_mod
    starts = sorted(per_start)
    return pl.DataFrame(
        {
            "start": pl.Series("start", starts, dtype=pl.Int64),
            "n_valid": pl.Series("n_valid", [per_start[s][0] for s in starts], dtype=pl.Int64),
            "n_5mc": pl.Series("n_5mc", [per_start[s][1] for s in starts], dtype=pl.Int64),
            "n_5hmc": pl.Series("n_5hmc", [per_start[s][2] for s in starts], dtype=pl.Int64),
        }
    )


def verify_merged_file(
    merged_path: Path,
    expected_dir: Path,
) -> dict[str, Any]:
    """Re-read the merged file and compare it to the per-haplotype sum."""
    coverage_mismatches = 0
    n_5mc_mismatches = 0
    n_5hmc_mismatches = 0
    sites_checked = 0
    emitted: list[str] = []
    cpg_counts: dict[str, int] = {}
    chrom: str | None = None
    buffer: list[list[str]] = []

    def compare(current: str, rows: list[list[str]]) -> None:
        nonlocal coverage_mismatches, n_5mc_mismatches, n_5hmc_mismatches, sites_checked
        observed = parse_merged_contig(rows).with_columns(pl.lit(current).alias("chrom"))
        expected_path = expected_dir / f"{current}.parquet"
        if not expected_path.is_file():
            coverage_mismatches += observed.height
            n_5mc_mismatches += observed.height
            n_5hmc_mismatches += observed.height
            sites_checked += observed.height
            cpg_counts[current] = observed.height
            return
        expected = pl.read_parquet(expected_path)
        sites_checked += max(observed.height, expected.height)
        cpg_counts[current] = observed.height
        coverage_mismatches += _mismatch_count(expected, observed, "n_valid")
        n_5mc_mismatches += _mismatch_count(expected, observed, "n_5mc")
        n_5hmc_mismatches += _mismatch_count(expected, observed, "n_5hmc")

    with gzip.open(merged_path, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            row_chrom = fields[0]
            if chrom is None:
                chrom = row_chrom
                emitted.append(row_chrom)
            elif row_chrom != chrom:
                compare(chrom, buffer)
                buffer = []
                chrom = row_chrom
                emitted.append(row_chrom)
            buffer.append(fields)
    if chrom is not None:
        compare(chrom, buffer)
    return {
        "coverage_mismatch_count": coverage_mismatches,
        "n_5mc_mismatch_count": n_5mc_mismatches,
        "n_5hmc_mismatch_count": n_5hmc_mismatches,
        "sites_checked": sites_checked,
        "emitted_contig_order": emitted,
        "cpg_count_per_chromosome": cpg_counts,
    }


def _repo_rel(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return resolved.as_posix()


def _require_inputs(paths: list[Path]) -> None:
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError("missing required input: " + "; ".join(missing))


@app.command()
def main(
    haplotype_1: Path = typer.Option(
        DEFAULT_DIR / "SAMPLE.wf_mods.1.bedmethyl.gz",
        "--haplotype-1",
    ),
    haplotype_2: Path = typer.Option(
        DEFAULT_DIR / "SAMPLE.wf_mods.2.bedmethyl.gz",
        "--haplotype-2",
    ),
    ungrouped: Path = typer.Option(
        DEFAULT_DIR / "SAMPLE.wf_mods.ungrouped.bedmethyl.gz",
        "--ungrouped",
    ),
    fai: Path = typer.Option(DEFAULT_FAI, "--fai"),
    output: Path = typer.Option(DEFAULT_OUTPUT, "--output"),
    qc_json: Path = typer.Option(DEFAULT_QC, "--qc-json"),
    work_dir: Path = typer.Option(
        REPO_ROOT / "outputs" / "tmp_haplotype_merge",
        "--work-dir",
    ),
) -> None:
    """Sum the three haplotype files and write merge QC."""
    helper = _load_helper()
    _self_check(helper.sum_haplotype_bedmethyl)
    inputs = [haplotype_1, haplotype_2, ungrouped]
    _require_inputs([*inputs, fai])
    fai_order = read_fai_order(fai)
    fai_index = {name: index for index, name in enumerate(fai_order)}
    labels = ("hap1", "hap2", "ungrouped")
    if work_dir.exists():
        for child in work_dir.rglob("*"):
            if child.is_file():
                child.unlink()
    work_dir.mkdir(parents=True, exist_ok=True)

    pivot_reports: dict[str, Any] = {}
    for label, path in zip(labels, inputs, strict=True):
        typer.echo(f"pivoting {path.name}")
        pivot_reports[label] = pivot_haplotype(path, work_dir / label)

    seen: set[str] = set()
    for report in pivot_reports.values():
        seen.update(report["contig_order"])
    unknown = sorted(name for name in seen if name not in fai_index)
    if unknown:
        qc_json.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "stopped": True,
            "reason": "haplotype contigs are not in the FASTA index",
            "unknown_contigs": unknown,
            "fai": str(fai.relative_to(REPO_ROOT)),
            "fai_contig_count": len(fai_order),
        }
        qc_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        raise typer.Exit(code=2)

    expected_dir = work_dir / "expected"
    expected_dir.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    function_mismatches = {column: 0 for column in COUNT_COLUMNS}
    emitted_plan: list[str] = []
    with gzip.open(output, "wb", compresslevel=6) as handle:
        for chrom in fai_order:
            parts: list[pl.DataFrame] = []
            for label in labels:
                parquet_path = work_dir / label / f"{chrom}.parquet"
                if parquet_path.is_file():
                    parts.append(pl.read_parquet(parquet_path))
            if not parts:
                continue
            summed = helper.sum_haplotype_bedmethyl(parts)
            added = independent_sum(parts)
            for column in COUNT_COLUMNS:
                function_mismatches[column] += _mismatch_count(summed, added, column)
            added.sort("start").write_parquet(expected_dir / f"{chrom}.parquet", compression="zstd")
            extras = _sum_extras(parts)
            _write_chrom(handle, summed, extras)
            emitted_plan.append(chrom)
            typer.echo(f"wrote {chrom} cpgs={summed.height}")

    verification = verify_merged_file(output, expected_dir)
    expected_order = [
        name for name in fai_order if name in set(verification["emitted_contig_order"])
    ]
    order_matches = verification["emitted_contig_order"] == expected_order
    qc = {
        "merged_bedmethyl": _repo_rel(output),
        "fai": _repo_rel(fai),
        "fai_contig_count": len(fai_order),
        "haplotypes": pivot_reports,
        "chromosome_order_matches_fai": order_matches,
        "emitted_contig_order": verification["emitted_contig_order"],
        "fai_order_of_emitted_contigs": expected_order,
        "planned_contig_order": emitted_plan,
        "cpg_count_per_chromosome": verification["cpg_count_per_chromosome"],
        "totals_check": {
            "definition": (
                "Per haplotype, coverage is the max N_valid of the m and h rows "
                "at a 0-based start. Merged coverage is the sum of those three "
                "values. Fractions are not averaged. The merged file was re-read "
                "and compared with that sum."
            ),
            "coverage_mismatch_count": verification["coverage_mismatch_count"],
            "n_5mc_mismatch_count": verification["n_5mc_mismatch_count"],
            "n_5hmc_mismatch_count": verification["n_5hmc_mismatch_count"],
            "sites_checked": verification["sites_checked"],
            "sum_haplotype_bedmethyl_vs_independent_join": function_mismatches,
        },
        "pooled_file_used_as_result": False,
    }
    qc_json.parent.mkdir(parents=True, exist_ok=True)
    qc_json.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    typer.echo(
        "totals-check coverage mismatches: "
        f"{verification['coverage_mismatch_count']} "
        f"order_matches_fai={order_matches}"
    )
    typer.echo(f"wrote {_repo_rel(qc_json)}")
    if verification["coverage_mismatch_count"] != 0 or not order_matches:
        raise typer.Exit(code=2)


if __name__ == "__main__":
    app()
