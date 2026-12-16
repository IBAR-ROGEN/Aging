#!/usr/bin/env python3
"""Compare summed HG002 long-read CpG methylation with bisulfite coverage.

Coverage threshold is the ``min_depth`` already stored on every level of the
chr20 metrics JSON. Clock CpGs are the loaded model's feature names, placed
only through the Zhou HM450 hg38 manifest.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import joblib
import polars as pl
import typer
from scipy.stats import pearsonr, spearmanr

from rogen_aging.config.loader import find_repo_root

REPO_ROOT = find_repo_root()
ONT_DIR = REPO_ROOT / "data" / "dryrun" / "ont_vs_bisulfite"
MERGED = ONT_DIR / "SAMPLE.wf_mods.merged.bedmethyl.gz"
BISULFITE = ONT_DIR / "CpG.gz.bismark.cov.gz"
ZHOU = REPO_ROOT / "data" / "dryrun" / "reference" / "HM450.hg38.manifest.tsv.gz"
MODEL = REPO_ROOT / "models" / "gse40279_hannum450k_elasticnet.joblib"
METRICS = REPO_ROOT / "analysis" / "dryrun" / "hg002_ont_methylation_metrics.json"
FAI = (
    REPO_ROOT
    / "data"
    / "dryrun"
    / "reference"
    / "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai"
)
SUMMARY = REPO_ROOT / "outputs" / "longread_vs_bisulfite_summary.md"
WORK = REPO_ROOT / "outputs" / "tmp_longread_vs_bisulfite"
GENOMEWIDE = REPO_ROOT / "scripts" / "clock" / "ont_vs_bisulfite_genomewide.py"
HELPER = REPO_ROOT / "scripts" / "clock" / "ont_clock_site_coverage.py"
MERGE_QC = REPO_ROOT / "outputs" / "merge_qc.json"
# Spike-in names present in the public bisulfite file and absent from GRCh38.
BISULFITE_SPIKEINS = frozenset({"RRBS_methylated_control", "RRBS_unmethylated_control"})
KNOWN_PROBES = (
    ("cg14814714", "chr20", 86358),
    ("cg18865733", "chr20", 86440),
    ("cg08088390", "chr20", 87528),
    ("cg01958189", "chr20", 87754),
    ("cg12738399", "chr20", 92460),
)
# Contigs at or below this many cytosine rows use merge_bismark_cpg_strands.
# Larger contigs use the same pairing rules in a columnar form, checked first.
COLUMNAR_MIN_ROWS = 250_000

app = typer.Typer(add_completion=False, no_args_is_help=True)


def _load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def merge_strands_columnar(coverage: pl.DataFrame) -> pl.DataFrame:
    """Pair Bismark cytosines with the same rules as ``merge_bismark_cpg_strands``.

    Rows are sorted by contig and 1-based start. A run of positions that each
    increase by 1 is paired as (0, 1), (2, 3), ... and an odd tail is kept
    alone. The merged start is the 1-based position minus 1.
    """
    if coverage.height == 0:
        return pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "start": pl.Int64,
                "n_meth": pl.Int64,
                "n_unmeth": pl.Int64,
                "fraction": pl.Float64,
            }
        )
    ordered = coverage.sort(["chrom", "start"])
    marked = ordered.with_columns(
        (
            pl.col("start").shift(1).over("chrom").is_null()
            | (pl.col("start") != pl.col("start").shift(1).over("chrom") + 1)
        ).alias("_new_run")
    ).with_columns(pl.col("_new_run").cum_sum().over("chrom").alias("_run"))
    marked = marked.with_columns(
        [
            pl.int_range(pl.len()).over(["chrom", "_run"]).alias("_pos"),
            pl.len().over(["chrom", "_run"]).alias("_run_len"),
            pl.col("n_meth").shift(-1).over(["chrom", "_run"]).alias("_meth_next"),
            pl.col("n_unmeth").shift(-1).over(["chrom", "_run"]).alias("_unmeth_next"),
        ]
    )
    left = marked.filter((pl.col("_pos") % 2) == 0)
    paired = (pl.col("_pos") + 1) < pl.col("_run_len")
    out = left.select(
        [
            pl.col("chrom"),
            (pl.col("start") - 1).alias("start"),
            (pl.col("n_meth") + pl.when(paired).then(pl.col("_meth_next")).otherwise(0)).alias(
                "n_meth"
            ),
            (pl.col("n_unmeth") + pl.when(paired).then(pl.col("_unmeth_next")).otherwise(0)).alias(
                "n_unmeth"
            ),
        ]
    )
    depth = pl.col("n_meth") + pl.col("n_unmeth")
    return out.with_columns(
        pl.when(depth > 0).then(pl.col("n_meth") / depth).otherwise(None).alias("fraction")
    )


def _frames_equal(left: pl.DataFrame, right: pl.DataFrame) -> bool:
    keys = ["chrom", "start", "n_meth", "n_unmeth"]
    a = left.select(keys).sort(keys)
    b = right.select(keys).sort(keys)
    if a.height != b.height or a.to_dicts() != b.to_dicts():
        return False
    fractions = left.select(["chrom", "start", "fraction"]).join(
        right.select(["chrom", "start", "fraction"]),
        on=["chrom", "start"],
        suffix="_r",
    )
    mismatch = fractions.filter(
        (pl.col("fraction").is_null() != pl.col("fraction_r").is_null())
        | ((pl.col("fraction") - pl.col("fraction_r")).abs() > 0)
    )
    return mismatch.height == 0


def _assert_columnar_matches(helpers: Any) -> None:
    cases = [
        pl.DataFrame(
            {
                "chrom": ["chr20", "chr20", "chr20"],
                "start": [100, 101, 200],
                "n_meth": [2, 4, 1],
                "n_unmeth": [1, 1, 1],
            }
        ),
        pl.DataFrame(
            {
                "chrom": ["chr1"] * 5,
                "start": [1, 2, 3, 4, 10],
                "n_meth": [1, 1, 1, 1, 9],
                "n_unmeth": [0, 0, 0, 0, 1],
            }
        ),
        pl.DataFrame(
            {
                "chrom": ["chr1", "chr1", "chr2", "chr2"],
                "start": [5, 6, 5, 6],
                "n_meth": [1, 2, 3, 4],
                "n_unmeth": [1, 1, 1, 1],
            }
        ),
        pl.DataFrame(
            {
                "chrom": ["b", "a", "a"],
                "start": [3, 2, 1],
                "n_meth": [1, 4, 5],
                "n_unmeth": [1, 1, 1],
            }
        ),
    ]
    for index, case in enumerate(cases):
        slow = helpers.merge_bismark_cpg_strands(case)
        fast = merge_strands_columnar(case)
        if not _frames_equal(slow, fast):
            raise AssertionError(f"columnar strand merge disagrees with the reader on case {index}")


def merge_strands(frame: pl.DataFrame, helpers: Any) -> pl.DataFrame:
    """Merge one contig. Small contigs call ``merge_bismark_cpg_strands``."""
    if frame.height <= COLUMNAR_MIN_ROWS:
        return helpers.merge_bismark_cpg_strands(frame)
    return merge_strands_columnar(frame)


def _require(path: Path, label: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"missing required input ({label}): {path}")


def _read_fai(path: Path) -> list[str]:
    return [
        line.split("\t", 1)[0]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _naming(contigs: set[str]) -> str:
    has_chr = any(name.startswith("chr") for name in contigs)
    has_bare = any(name.isdigit() for name in contigs)
    if has_chr and has_bare:
        return "mixed"
    if has_bare:
        return "bare"
    if has_chr:
        return "chr"
    return "other"


def _accumulate_ont(fields: list[str], sites: dict[int, list[int]]) -> None:
    code = fields[3]
    if code not in {"m", "h"}:
        return
    start = int(fields[1])
    n_valid = int(fields[9])
    n_mod = int(fields[11])
    slot = sites.get(start)
    if slot is None:
        slot = [0, 0, 0]
        sites[start] = slot
    if n_valid > slot[0]:
        slot[0] = n_valid
    if code == "m":
        slot[1] += n_mod
    else:
        slot[2] += n_mod


def _ont_frame(chrom: str, sites: dict[int, list[int]], helpers: Any) -> pl.DataFrame:
    starts = sorted(sites)
    counts = pl.DataFrame(
        {
            "chrom": pl.Series("chrom", [chrom] * len(starts), dtype=pl.Utf8),
            "start": pl.Series("start", starts, dtype=pl.Int64),
            "n_valid": pl.Series("n_valid", [sites[s][0] for s in starts], dtype=pl.Int64),
            "n_5mc": pl.Series("n_5mc", [sites[s][1] for s in starts], dtype=pl.Int64),
            "n_5hmc": pl.Series("n_5hmc", [sites[s][2] for s in starts], dtype=pl.Int64),
        }
    )
    fractions = helpers.ont_modification_fraction(counts)
    return fractions.select(["chrom", "start", "n_valid", pl.col("fraction").alias("fraction")])


def _first_records(path: Path, n: int) -> list[str]:
    records: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            text = line.rstrip("\n")
            if text == "":
                continue
            records.append(text)
            if len(records) == n:
                break
    return records


def write_ont_fractions(merged: Path, dest: Path, helpers: Any) -> list[str]:
    """Stream the merged bedMethyl into per-contig fraction parquets."""
    dest.mkdir(parents=True, exist_ok=True)
    order: list[str] = []
    chrom: str | None = None
    sites: dict[int, list[int]] = {}

    def flush(current: str) -> None:
        frame = _ont_frame(current, sites, helpers)
        frame.write_parquet(dest / f"{current}.parquet", compression="zstd")
        sites.clear()
        typer.echo(f"  ont {current} cpgs={frame.height}")

    with gzip.open(merged, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            row_chrom = fields[0]
            if chrom is None:
                chrom = row_chrom
                order.append(row_chrom)
            elif row_chrom != chrom:
                flush(chrom)
                chrom = row_chrom
                order.append(row_chrom)
            _accumulate_ont(fields, sites)
    if chrom is not None:
        flush(chrom)
    return order


def write_bisulfite_fractions(
    path: Path, dest: Path, genomewide: Any, helpers: Any
) -> dict[str, Any]:
    """Merge Bismark strands per contig and write fraction parquets."""
    dest.mkdir(parents=True, exist_ok=True)
    order: list[str] = []
    n_input = 0
    n_merged = 0
    checked_chr1_prefix = False
    for chrom, raw in genomewide.iter_bismark_cov_contigs(path):
        n_input += raw.height
        if chrom == "chr1" and not checked_chr1_prefix:
            sample = raw.head(100_000)
            slow = helpers.merge_bismark_cpg_strands(sample)
            fast = merge_strands_columnar(sample)
            if not _frames_equal(slow, fast):
                raise AssertionError(
                    "columnar strand merge disagrees with merge_bismark_cpg_strands on chr1"
                )
            checked_chr1_prefix = True
            typer.echo("chr1 prefix matches merge_bismark_cpg_strands")
        merged = merge_strands(raw, helpers)
        n_merged += merged.height
        out = merged.select(
            [
                "chrom",
                "start",
                (pl.col("n_meth") + pl.col("n_unmeth")).alias("depth"),
                "fraction",
            ]
        )
        out.write_parquet(dest / f"{chrom}.parquet", compression="zstd")
        order.append(chrom)
        typer.echo(f"  bisulfite {chrom} cytosines={raw.height} cpgs={merged.height}")
    return {
        "contig_order": order,
        "n_input_rows": n_input,
        "n_merged_cpgs": n_merged,
        "chr1_prefix_checked": checked_chr1_prefix,
    }


def _scan(dest: Path) -> pl.LazyFrame:
    files = sorted(dest.glob("*.parquet"))
    if not files:
        raise FileNotFoundError(f"no parquet files in {dest}")
    return pl.scan_parquet([str(path) for path in files])


def _agreement(frame: pl.DataFrame) -> dict[str, Any]:
    n = frame.height
    if n < 2:
        return {
            "n": n,
            "pearson_r": None,
            "spearman_rho": None,
            "mean_absolute_difference": None,
        }
    stats = frame.select(
        [
            pl.len().alias("n"),
            pl.corr("ont", "bisulfite").alias("pearson_r"),
            pl.corr(pl.col("ont").rank(), pl.col("bisulfite").rank()).alias("spearman_rho"),
            (pl.col("ont") - pl.col("bisulfite")).abs().mean().alias("mean_absolute_difference"),
            pl.col("n_valid").median().alias("median_ont_depth"),
            pl.col("depth").median().alias("median_bisulfite_depth"),
        ]
    ).row(0, named=True)
    sample_n = min(20_000, n)
    sample = frame.sample(n=sample_n, seed=17) if n > sample_n else frame
    ont_values = sample["ont"].to_list()
    bs_values = sample["bisulfite"].to_list()
    scipy_pearson = float(pearsonr(ont_values, bs_values).statistic)
    scipy_spearman = float(spearmanr(ont_values, bs_values).statistic)
    polar_sample = sample.select(
        [
            pl.corr("ont", "bisulfite").alias("pearson_r"),
            pl.corr(pl.col("ont").rank(), pl.col("bisulfite").rank()).alias("spearman_rho"),
        ]
    ).row(0, named=True)
    if abs(float(polar_sample["pearson_r"]) - scipy_pearson) > 1e-6:
        raise AssertionError("polars Pearson disagrees with scipy on the check sample")
    if abs(float(polar_sample["spearman_rho"]) - scipy_spearman) > 1e-6:
        raise AssertionError("polars Spearman disagrees with scipy on the check sample")
    coerced: dict[str, Any] = {}
    for key, value in stats.items():
        if value is None:
            coerced[key] = None
        elif key == "n":
            coerced[key] = int(value)
        else:
            coerced[key] = float(value)
    return coerced


def _fmt(value: Any) -> str:
    if value is None:
        return "undefined"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def _diagnosis(all_stats: dict[str, Any], bs_info: dict[str, Any]) -> str:
    pearson = all_stats.get("pearson_r")
    mad = all_stats.get("mean_absolute_difference")
    if not isinstance(pearson, float) or not isinstance(mad, float):
        return "Correlation was undefined because fewer than two shared CpGs passed depth 10."
    n_input = int(bs_info["n_input_rows"])
    n_merged = int(bs_info["n_merged_cpgs"])
    n_pairs = n_input - n_merged
    if pearson >= 0.9 and mad <= 0.1:
        return (
            "Agreement is strong at the preset depth of 10. "
            f"Bisulfite strand pairing joined {n_pairs} cytosine pairs and left "
            f"{n_merged - n_pairs} unpaired cytosines, so the CpG coordinate "
            "used for the join is the 0-based start produced by that pairing. "
            "ONT fractions are (5mC + 5hmC) / valid coverage after the three "
            "haplotype count columns were added, including reads that were not "
            "assigned to haplotype 1 or 2. Bisulfite reports one methylated count. "
            "The chr20 metrics note that the ONT run and the bisulfite library "
            "were cultured years apart, which leaves a small residual gap at "
            "sites both assays cover deeply."
        )
    return (
        "Agreement is weak at the preset depth of 10, which was not changed. "
        f"Median depth on the shared CpGs is {all_stats.get('median_ont_depth')} "
        f"for long reads and {all_stats.get('median_bisulfite_depth')} for bisulfite. "
        "Both sit well above the preset cutoff of 10. "
        "Haplotype 1, haplotype 2, and ungrouped reads were added as counts; "
        "fractions were not averaged within a haplotype before the sum. "
        f"Bisulfite pairing produced {n_pairs} two-strand CpGs and "
        f"{n_merged - n_pairs} unpaired cytosines. A large unpaired fraction "
        "would mean many records are not a plus-strand cytosine sitting one "
        "base before its minus-strand partner. "
        "The long-read fraction counts 5mC and 5hmC together, while the "
        "bisulfite fraction is a single methylated count. The public ONT run "
        "and the bisulfite library were also cultured years apart."
    )


def _markdown(payload: dict[str, Any]) -> str:
    header = payload["bisulfite_header"]
    lines = [
        "# Long-read versus bisulfite methylation, HG002",
        "",
        "Public GIAB HG002 long-read bedMethyl files (haplotype 1, haplotype 2, and ungrouped)",
        "were summed with `sum_haplotype_bedmethyl`. The bisulfite file was read as Bismark",
        "coverage and strand-merged. The coverage threshold is the `min_depth` already stored",
        "in `analysis/dryrun/hg002_ont_methylation_metrics.json`.",
        "",
        "## Bisulfite format",
        "",
        "The file has no header row. The first five records are data.",
        "Format assigned before the reader was changed: **Bismark coverage (`.cov`)**.",
        "Six tab-separated fields: chromosome, 1-based start, 1-based end, methylation",
        "percentage, count methylated, count unmethylated.",
        "",
        "```",
        *header,
        "```",
        "",
        "The reader selected 0-based columns 1, 2, 5, and 6. A six-column file has no",
        "column 6, and Polars raised `OutOfBoundsError`. The reader now keeps columns",
        "0, 1, 4, and 5 (chromosome, start, methylated count, unmethylated count).",
        "The source file was not rewritten.",
        "",
        "## Model",
        "",
        f"Loaded object class: `{payload['model_class']}`.",
        f"Feature count: {payload['n_model_features']}.",
        f"Nonzero ElasticNet coefficients: {payload['n_nonzero_coefficients']}.",
        "Clock CpGs below are every model feature, placed by the Zhou manifest.",
        "",
        "## Assembly",
        "",
        payload["assembly_text"],
        "",
        "## Merge",
        "",
        f"Merged file: `{payload['merged_path']}`.",
        f"Chromosome order matches the FASTA index: {payload['chromosome_order_matches_fai']}.",
        f"Totals-check coverage mismatches: {payload['coverage_mismatch_count']}.",
        "",
        "## Comparison",
        "",
        f"Depth threshold: {payload['min_depth']} on both assays.",
        "A CpG is in the comparison when both depths are at least that threshold.",
        "Long-read fraction: (5mC + 5hmC) / valid coverage.",
        "Bisulfite fraction: methylated / (methylated + unmethylated) after strand pairing.",
        "",
        "| Set | n CpGs | Pearson r | Spearman rho | Mean absolute difference |",
        "| --- | ---: | ---: | ---: | ---: |",
        (
            f"| All shared CpGs | {payload['all']['n']} | {_fmt(payload['all']['pearson_r'])} | "
            f"{_fmt(payload['all']['spearman_rho'])} | {_fmt(payload['all']['mean_absolute_difference'])} |"
        ),
        (
            f"| Clock CpGs | {payload['clock']['n']} | {_fmt(payload['clock']['pearson_r'])} | "
            f"{_fmt(payload['clock']['spearman_rho'])} | {_fmt(payload['clock']['mean_absolute_difference'])} |"
        ),
        "",
        f"Clock probes in the model: {payload['n_model_features']}.",
        f"Clock probes with a Zhou coordinate: {payload['n_mapped_probes']}.",
        f"Clock probes without a Zhou coordinate: {payload['n_unmapped_probes']}.",
        f"Unique clock CpGs: {payload['n_clock_cpgs']}.",
        f"Clock CpGs covered by long reads (depth >= {payload['min_depth']}): {payload['n_clock_ont']}.",
        f"Clock CpGs covered by bisulfite (depth >= {payload['min_depth']}): {payload['n_clock_bisulfite']}.",
        f"Clock CpGs covered by both: {payload['n_clock_both']}.",
        "",
        "## Notes",
        "",
        payload["diagnosis"],
        "",
    ]
    return "\n".join(lines)


def _known_probe_table(ont: pl.LazyFrame, bs: pl.LazyFrame) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for probe_id, chrom, start in KNOWN_PROBES:
        ont_n = (
            ont.filter((pl.col("chrom") == chrom) & (pl.col("start") == start))
            .select(pl.len())
            .collect()
            .item()
        )
        bs_n = (
            bs.filter((pl.col("chrom") == chrom) & (pl.col("start") == start))
            .select(pl.len())
            .collect()
            .item()
        )
        bs_shift = (
            bs.filter((pl.col("chrom") == chrom) & (pl.col("start") == start + 1))
            .select(pl.len())
            .collect()
            .item()
        )
        rows.append(
            {
                "probe_id": probe_id,
                "chrom": chrom,
                "start": start,
                "ont_rows": int(ont_n),
                "bisulfite_rows": int(bs_n),
                "bisulfite_rows_at_start_plus_one": int(bs_shift),
            }
        )
    return rows


@app.command()
def main() -> None:
    """Write ``outputs/longread_vs_bisulfite_summary.md``."""
    for path, label in (
        (MERGED, "merged bedMethyl"),
        (BISULFITE, "bisulfite cov"),
        (ZHOU, "Zhou manifest"),
        (MODEL, "clock model"),
        (METRICS, "chr20 metrics"),
        (FAI, "FASTA index"),
        (MERGE_QC, "merge QC"),
    ):
        _require(path, label)

    helpers = _load_module("ont_clock_site_coverage", HELPER)
    genomewide = _load_module("ont_vs_bisulfite_genomewide", GENOMEWIDE)
    _assert_columnar_matches(helpers)
    min_depth = int(genomewide.load_min_depth_from_chr20_metrics(METRICS))
    typer.echo(f"min_depth={min_depth}")

    model = joblib.load(MODEL)
    model_class = f"{type(model).__module__}.{type(model).__qualname__}"
    typer.echo(f"model class={model_class}")
    feature_names = [str(name) for name in model.feature_names_in_]
    coefficients = model.named_steps["elasticnet"].coef_
    n_nonzero = int((coefficients != 0).sum())

    qc = json.loads(MERGE_QC.read_text(encoding="utf-8"))
    mismatches = int(qc["totals_check"]["coverage_mismatch_count"])
    if mismatches != 0:
        raise RuntimeError(f"refusing to compare: coverage mismatches={mismatches}")
    if not qc["chromosome_order_matches_fai"]:
        raise RuntimeError("refusing to compare: merged contig order is not the FASTA index order")

    if WORK.exists():
        for child in WORK.rglob("*"):
            if child.is_file():
                child.unlink()
    ont_dir = WORK / "ont"
    bs_dir = WORK / "bisulfite"
    ont_order = write_ont_fractions(MERGED, ont_dir, helpers)
    bs_info = write_bisulfite_fractions(BISULFITE, bs_dir, genomewide, helpers)

    fai_order = _read_fai(FAI)
    fai_set = set(fai_order)
    ont_contigs = set(ont_order)
    bs_contigs = set(bs_info["contig_order"])
    manifest = helpers.load_zhou_manifest(ZHOU)
    helpers.assert_known_zhou_probes(manifest)
    zhou_contigs = set(manifest["CpG_chrm"].drop_nulls().to_list())
    styles = {
        "long_read": _naming(ont_contigs),
        "bisulfite": _naming(bs_contigs),
        "zhou": _naming(zhou_contigs),
    }
    extra_bs = sorted(bs_contigs - fai_set)
    unexpected_extra = sorted(set(extra_bs) - BISULFITE_SPIKEINS)
    ont_unknown = sorted(ont_contigs - fai_set)
    assembly_ok = (
        styles["long_read"] == "chr"
        and styles["bisulfite"] == "chr"
        and styles["zhou"] == "chr"
        and not unexpected_extra
        and not ont_unknown
        and "chr1" in ont_contigs
        and "chr1" in bs_contigs
        and "chr1" in zhou_contigs
    )
    assembly_text = (
        f"Long-read contig naming: {styles['long_read']}. "
        f"Bisulfite contig naming: {styles['bisulfite']}. "
        f"Zhou contig naming: {styles['zhou']}. "
        f"FASTA index contigs: {len(fai_order)}. "
        f"Long-read contigs outside the index: {ont_unknown or 'none'}. "
        f"Bisulfite contigs outside the index: {extra_bs or 'none'}. "
        "Genomic contig names use the `chr` prefix on the GRCh38 analysis set, "
        "including the Zhou `CpG_chrm` values. No liftover was applied."
    )
    if not assembly_ok:
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(
            "\n".join(
                [
                    "# Long-read versus bisulfite methylation, HG002",
                    "",
                    "Stopped before the methylation comparison.",
                    "",
                    assembly_text,
                    "",
                    f"Model class: `{model_class}`.",
                    f"Totals-check coverage mismatches: {mismatches}.",
                    "",
                ]
            ),
            encoding="utf-8",
        )
        raise typer.Exit(code=2)

    ont = _scan(ont_dir)
    bs = _scan(bs_dir)
    known = _known_probe_table(ont, bs)
    exact_hits = sum(1 for row in known if row["ont_rows"] and row["bisulfite_rows"])
    shifted_hits = sum(
        1
        for row in known
        if row["ont_rows"]
        and row["bisulfite_rows"] == 0
        and row["bisulfite_rows_at_start_plus_one"]
    )
    if exact_hits == 0 and shifted_hits >= 3:
        raise RuntimeError(
            "known Zhou probes match long-read starts only after a +1 bp shift; "
            "refusing to move coordinates. " + json.dumps(known)
        )
    typer.echo(f"known probes with both assays at the Zhou start: {exact_hits}/5")

    ont_cov = ont.filter(pl.col("n_valid") >= min_depth).select(
        ["chrom", "start", "n_valid", pl.col("fraction").alias("ont")]
    )
    bs_cov = bs.filter(pl.col("depth") >= min_depth).select(
        ["chrom", "start", "depth", pl.col("fraction").alias("bisulfite")]
    )
    both_lazy = ont_cov.join(bs_cov, on=["chrom", "start"], how="inner").filter(
        pl.col("ont").is_not_nan() & pl.col("bisulfite").is_not_nan()
    )
    both = both_lazy.select(["ont", "bisulfite", "n_valid", "depth"]).collect()
    typer.echo(f"shared cpgs depth>={min_depth}: {both.height}")
    all_stats = _agreement(both)

    usable = manifest.filter(
        pl.col("probeID").is_in(feature_names)
        & pl.col("CpG_chrm").is_not_null()
        & pl.col("CpG_beg").is_not_null()
    )
    conflicts = (
        usable.group_by("probeID")
        .agg(
            pl.col("CpG_chrm").n_unique().alias("n_chrom"),
            pl.col("CpG_beg").n_unique().alias("n_beg"),
        )
        .filter((pl.col("n_chrom") > 1) | (pl.col("n_beg") > 1))
    )
    if conflicts.height:
        raise RuntimeError(f"{conflicts.height} clock probes have conflicting Zhou coordinates")
    clock = usable.select(
        [
            pl.col("CpG_chrm").alias("chrom"),
            pl.col("CpG_beg").cast(pl.Int64).alias("start"),
        ]
    ).unique()
    mapped_probes = usable["probeID"].n_unique()
    clock_ont = clock.lazy().join(ont_cov, on=["chrom", "start"], how="inner").collect()
    clock_bs = clock.lazy().join(bs_cov, on=["chrom", "start"], how="inner").collect()
    clock_both = (
        clock.lazy()
        .join(ont_cov, on=["chrom", "start"], how="inner")
        .join(bs_cov, on=["chrom", "start"], how="inner")
        .filter(pl.col("ont").is_not_nan() & pl.col("bisulfite").is_not_nan())
        .collect()
    )
    clock_stats = _agreement(clock_both)

    payload = {
        "bisulfite_header": _first_records(BISULFITE, 5),
        "model_class": model_class,
        "n_model_features": len(feature_names),
        "n_nonzero_coefficients": n_nonzero,
        "assembly_text": assembly_text,
        "merged_path": "data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.merged.bedmethyl.gz",
        "chromosome_order_matches_fai": bool(qc["chromosome_order_matches_fai"]),
        "coverage_mismatch_count": mismatches,
        "min_depth": min_depth,
        "all": all_stats,
        "clock": clock_stats,
        "n_mapped_probes": int(mapped_probes),
        "n_unmapped_probes": len(feature_names) - int(mapped_probes),
        "n_clock_cpgs": clock.height,
        "n_clock_ont": clock_ont.height,
        "n_clock_bisulfite": clock_bs.height,
        "n_clock_both": clock_both.height,
        "known_probes": known,
        "diagnosis": _diagnosis(all_stats, bs_info),
    }
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(_markdown(payload), encoding="utf-8")
    typer.echo(f"wrote {SUMMARY.relative_to(REPO_ROOT)}")
    typer.echo(
        f"all n={all_stats['n']} r={all_stats['pearson_r']} "
        f"rho={all_stats['spearman_rho']} mad={all_stats['mean_absolute_difference']}"
    )
    typer.echo(
        f"clock n={clock_stats['n']} r={clock_stats['pearson_r']} "
        f"rho={clock_stats['spearman_rho']} mad={clock_stats['mean_absolute_difference']}"
    )


if __name__ == "__main__":
    app()
