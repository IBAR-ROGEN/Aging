#!/usr/bin/env python3
"""Build a human-fill allele-direction worklist for the 47-variant panel.

Copies only values that are literally present in named repo files. Does not
infer studied allele or effect direction from frequency, REF/ALT order, panel
minor allele, LongevityMap, or any other database. Multi-allelic sites keep
every listed ALT (never the first only). A/T and C/G sites are flagged only;
strand is never resolved from allele letters.

Example:
    uv run python scripts/curation/build_allele_direction_worklist.py
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import subprocess
import sys
import urllib.error
import urllib.request
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import polars as pl
import typer

from rogen_aging.config import find_repo_root
from rogen_aging.longevity.allele_harmonize import is_palindromic

REPO_ROOT = find_repo_root()
DEFAULT_CURATION = REPO_ROOT / "data" / "curation" / "longevity_allele_direction.csv"
DEFAULT_VARIANTS = REPO_ROOT / "data" / "processed" / "variants_47_input_v2.csv"
DEFAULT_EVIDENCE = REPO_ROOT / "data" / "processed" / "allele_evidence_47.csv"
DEFAULT_AUDIT = REPO_ROOT / "analysis" / "panel" / "allele_audit_47.csv"
DEFAULT_WORKLIST = REPO_ROOT / "outputs" / "allele_direction_worklist.csv"
DEFAULT_STATUS = REPO_ROOT / "outputs" / "allele_direction_status.json"
DEFAULT_VALIDATOR = REPO_ROOT / "outputs" / "allele_direction_validator_report.json"
EXPECTED_N = 47
ALLELE_RE = re.compile(r"^[ACGT]+$")
PMID_RE = re.compile(r"(?i)\bPMID[:\s#]*([0-9]{5,9})\b")
HUMAN_FILL_FIELDS = (
    "studied_allele",
    "direction",
    "cohort",
    "sample_size",
    "pmid",
    "page_or_table_reference",
)
SKIP_DIR_NAMES = {
    ".git",
    ".venv",
    "node_modules",
    "__pycache__",
    ".mypy_cache",
    ".pytest_cache",
    ".ruff_cache",
    "uv.lock",
}
TEXT_SUFFIXES = {
    ".md",
    ".txt",
    ".csv",
    ".tsv",
    ".json",
    ".yml",
    ".yaml",
    ".py",
    ".R",
    ".r",
    ".cff",
    ".toml",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _git_commit() -> str:
    completed = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return completed.stdout.strip()


def _repo_relative(path: Path) -> str:
    resolved = path.resolve()
    root = REPO_ROOT.resolve()
    try:
        return resolved.relative_to(root).as_posix()
    except ValueError:
        return str(path)


def _cell(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"null", "none", "nan"}:
        return ""
    return text


def _count_filled(frame: pl.DataFrame, column: str) -> int:
    return frame.filter(pl.col(column).fill_null("").cast(pl.Utf8).str.strip_chars() != "").height


def load_curation(path: Path) -> pl.DataFrame:
    """Load longevity_allele_direction.csv and assert the 47-row ground truth."""
    assert path.is_file(), f"STOP: missing longevity_allele_direction.csv at {path}"
    frame = pl.read_csv(path, infer_schema_length=0)
    required = {
        "rsid",
        "gene",
        "longevity_associated_allele",
        "comparison",
        "source_pmid",
        "population",
        "notes",
    }
    missing = sorted(required - set(frame.columns))
    assert not missing, f"STOP: curation missing columns: {missing}"
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: computed={frame.height} ground_truth={EXPECTED_N}"
    return frame


def load_panel(path: Path) -> pl.DataFrame:
    assert path.is_file(), f"MISSING INPUT: {path}"
    frame = pl.read_csv(
        path,
        schema_overrides={
            "chrom": pl.Utf8,
            "pos": pl.Utf8,
            "ref": pl.Utf8,
            "alt": pl.Utf8,
            "rsid": pl.Utf8,
            "gene_symbol": pl.Utf8,
            "alt_source": pl.Utf8,
            "alt_evidence": pl.Utf8,
            "alt_status": pl.Utf8,
        },
    )
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: computed={frame.height} ground_truth={EXPECTED_N}"
    return frame


def load_evidence(path: Path) -> pl.DataFrame:
    assert path.is_file(), f"MISSING INPUT: {path}"
    return pl.read_csv(path, infer_schema_length=0)


def load_audit(path: Path) -> pl.DataFrame:
    assert path.is_file(), f"MISSING INPUT: {path}"
    return pl.read_csv(path, infer_schema_length=0)


def _add_allele(
    bucket: dict[str, list[str]],
    allele: str,
    source: str,
) -> None:
    allele = allele.strip().upper()
    if not ALLELE_RE.match(allele):
        return
    refs = bucket.setdefault(allele, [])
    if source not in refs:
        refs.append(source)


def _parse_allele_support(raw: str, file_label: str, column: str) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    for token in raw.split("|"):
        token = token.strip()
        if not token or "=" not in token:
            continue
        allele, _rest = token.split("=", 1)
        allele = allele.strip().upper()
        if ALLELE_RE.match(allele):
            out.append((allele, f"{file_label}:{column}"))
    return out


def collect_listed_alleles(
    panel: pl.DataFrame,
    evidence: pl.DataFrame,
    audit: pl.DataFrame,
) -> dict[str, dict[str, list[str]]]:
    """Map rsid → listed_allele → named source references (file:column)."""
    evidence_by_rsid = { _cell(r["rsid"]): r for r in evidence.iter_rows(named=True) }
    audit_by_rsid = { _cell(r["rsid"]): r for r in audit.iter_rows(named=True) }
    panel_path = "data/processed/variants_47_input_v2.csv"
    evidence_path = "data/processed/allele_evidence_47.csv"
    audit_path = "analysis/panel/allele_audit_47.csv"

    by_rsid: dict[str, dict[str, list[str]]] = {}
    for row in panel.iter_rows(named=True):
        rsid = _cell(row["rsid"])
        bucket: dict[str, list[str]] = {}
        _add_allele(bucket, _cell(row["alt"]), f"{panel_path}:alt")

        erow = evidence_by_rsid.get(rsid)
        if erow is not None:
            lm = _cell(erow.get("longevitymap_alt_allele"))
            if lm:
                _add_allele(bucket, lm, f"{evidence_path}:longevitymap_alt_allele")
            for part in _cell(erow.get("eqtl_alleles_fdr05")).split("|"):
                _add_allele(bucket, part, f"{evidence_path}:eqtl_alleles_fdr05")
            for allele, source in _parse_allele_support(
                _cell(erow.get("allele_support")),
                evidence_path,
                "allele_support",
            ):
                _add_allele(bucket, allele, source)

        arow = audit_by_rsid.get(rsid)
        if arow is not None:
            # Keep every Ensembl ALT; never take only the first.
            for part in _cell(arow.get("ensembl_alts")).split("|"):
                _add_allele(bucket, part, f"{audit_path}:ensembl_alts")
            panel_alt = _cell(arow.get("panel_alt"))
            if panel_alt:
                _add_allele(bucket, panel_alt, f"{audit_path}:panel_alt")

        assert bucket, f"STOP: no listed alleles for {rsid}"
        by_rsid[rsid] = bucket
    return by_rsid


def build_worklist(
    curation: pl.DataFrame,
    panel: pl.DataFrame,
    listed: dict[str, dict[str, list[str]]],
) -> list[dict[str, str]]:
    """One row per variant × listed allele; human-fill fields stay empty."""
    curation_by_rsid = { _cell(r["rsid"]): r for r in curation.iter_rows(named=True) }
    rows: list[dict[str, str]] = []
    for prow in panel.iter_rows(named=True):
        rsid = _cell(prow["rsid"])
        gene = _cell(prow["gene_symbol"])
        ref = _cell(prow["ref"]).upper()
        alt = _cell(prow["alt"]).upper()
        palindrome_flag = (
            "orientation cannot be inferred from frequency"
            if is_palindromic(ref, alt)
            else ""
        )
        crow = curation_by_rsid[rsid]
        curation_notes = _cell(crow.get("notes"))
        curation_allele = _cell(crow.get("longevity_associated_allele"))
        curation_pmid = _cell(crow.get("source_pmid"))
        curation_population = _cell(crow.get("population"))
        curation_comparison = _cell(crow.get("comparison"))

        source_bits: list[str] = []
        if curation_notes:
            source_bits.append(
                "data/curation/longevity_allele_direction.csv:notes="
                + curation_notes.replace("\n", " ").strip()
            )
        if curation_allele:
            source_bits.append(
                "data/curation/longevity_allele_direction.csv:"
                f"longevity_associated_allele={curation_allele}"
            )
        if curation_pmid:
            source_bits.append(
                "data/curation/longevity_allele_direction.csv:source_pmid="
                + curation_pmid
            )
        if curation_population:
            source_bits.append(
                "data/curation/longevity_allele_direction.csv:population="
                + curation_population
            )
        if curation_comparison:
            source_bits.append(
                "data/curation/longevity_allele_direction.csv:comparison="
                + curation_comparison
            )
        source_bits.append(
            f"data/processed/variants_47_input_v2.csv:ref={ref}"
        )
        source_bits.append(
            f"data/processed/variants_47_input_v2.csv:alt={alt}"
        )

        allele_map = listed[rsid]
        for allele in sorted(allele_map):
            allele_sources = "; ".join(allele_map[allele])
            combined_sources = "; ".join(source_bits + [f"listed_allele_sources={allele_sources}"])
            rows.append(
                {
                    "rsid": rsid,
                    "gene": gene,
                    "listed_allele": allele,
                    "panel_ref": ref,
                    "panel_alt": alt,
                    "palindrome_flag": palindrome_flag,
                    "source_references": combined_sources,
                    "curation_notes": curation_notes,
                    # Human-fill fields: copy only when literally present in curation.
                    # Never invent direction. ``comparison`` is recorded in
                    # source_references when non-empty; it is not assumed to be direction.
                    "studied_allele": curation_allele,
                    "direction": "",
                    "cohort": curation_population,
                    "sample_size": "",
                    "pmid": curation_pmid,
                    "page_or_table_reference": "",
                    "pmid_check": "",
                }
            )
    return rows


def discover_pmids(repo_root: Path) -> dict[str, list[str]]:
    """Return PMID → list of repo-relative paths where it appears literally."""
    found: dict[str, list[str]] = defaultdict(list)
    for path in repo_root.rglob("*"):
        if not path.is_file():
            continue
        if any(part in SKIP_DIR_NAMES for part in path.parts):
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        # Skip large generated tables that are not citation sources.
        try:
            if path.stat().st_size > 2_000_000:
                continue
        except OSError:
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        rel = _repo_relative(path)
        for match in PMID_RE.finditer(text):
            pmid = match.group(1)
            if rel not in found[pmid]:
                found[pmid].append(rel)
    return dict(sorted(found.items(), key=lambda item: int(item[0])))


def pubmed_esummary(pmids: list[str]) -> dict[str, str]:
    """Query PubMed esummary; return pmid → 'Author Year Title' or UNVERIFIED."""
    if not pmids:
        return {}
    checks: dict[str, str] = {}
    # Batch to keep the URL short.
    batch_size = 50
    for start in range(0, len(pmids), batch_size):
        batch = pmids[start : start + batch_size]
        ids = ",".join(batch)
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            f"?db=pubmed&id={ids}&retmode=json"
        )
        try:
            with urllib.request.urlopen(url, timeout=30) as response:
                payload = json.loads(response.read().decode("utf-8"))
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError):
            for pmid in batch:
                checks[pmid] = "UNVERIFIED"
            continue

        result = payload.get("result", {})
        for pmid in batch:
            record = result.get(pmid)
            if not isinstance(record, dict):
                checks[pmid] = "UNVERIFIED"
                continue
            authors = record.get("authors") or []
            first_author = ""
            if authors and isinstance(authors[0], dict):
                first_author = str(authors[0].get("name") or "").strip()
            year = str(record.get("pubdate") or "").strip().split(" ")[0]
            title = str(record.get("title") or "").strip()
            if not (first_author and year and title):
                checks[pmid] = "UNVERIFIED"
                continue
            checks[pmid] = f"{first_author} {year} {title}"
    return checks


def apply_pmid_checks(rows: list[dict[str, str]], checks: dict[str, str]) -> None:
    for row in rows:
        pmid = row["pmid"].strip()
        if not pmid:
            row["pmid_check"] = ""
            continue
        # Only accept digits already present; never invent a PMID.
        digits = re.sub(r"[^0-9]", "", pmid)
        row["pmid_check"] = checks.get(digits, "UNVERIFIED" if digits else "")


def write_worklist(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "rsid",
        "gene",
        "listed_allele",
        "panel_ref",
        "panel_alt",
        "palindrome_flag",
        "source_references",
        "curation_notes",
        "studied_allele",
        "direction",
        "cohort",
        "sample_size",
        "pmid",
        "page_or_table_reference",
        "pmid_check",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def validator_report(rows: list[dict[str, str]]) -> dict[str, Any]:
    missing: dict[str, list[str]] = {field: [] for field in HUMAN_FILL_FIELDS}
    ready: list[str] = []
    for row in rows:
        key = f"{row['rsid']}|{row['listed_allele']}"
        empty_fields = [field for field in HUMAN_FILL_FIELDS if not row[field].strip()]
        if not empty_fields:
            ready.append(key)
        for field in empty_fields:
            missing[field].append(key)
    return {
        "n_worklist_rows": len(rows),
        "n_ready_for_validator": len(ready),
        "ready_rows": ready,
        "n_missing_by_field": {field: len(keys) for field, keys in missing.items()},
        "missing_by_field": missing,
        "note": (
            "Ready means every human-fill field is non-empty. This script does not "
            "fill those fields to make the validator pass."
        ),
    }


def main(
    curation: Path = typer.Option(DEFAULT_CURATION, "--curation"),
    variants: Path = typer.Option(DEFAULT_VARIANTS, "--variants"),
    evidence: Path = typer.Option(DEFAULT_EVIDENCE, "--evidence"),
    audit: Path = typer.Option(DEFAULT_AUDIT, "--audit"),
    worklist_out: Path = typer.Option(DEFAULT_WORKLIST, "--worklist-out"),
    status_out: Path = typer.Option(DEFAULT_STATUS, "--status-out"),
    validator_out: Path = typer.Option(DEFAULT_VALIDATOR, "--validator-out"),
) -> None:
    """Build worklist, PubMed pmid_check map, status JSON, and validator report."""
    curation_frame = load_curation(curation)
    before = {
        "n_rows": curation_frame.height,
        "n_filled_allele": _count_filled(curation_frame, "longevity_associated_allele"),
        "n_filled_pmid": _count_filled(curation_frame, "source_pmid"),
    }
    typer.echo(
        "BEFORE "
        f"rows={before['n_rows']} "
        f"filled_allele={before['n_filled_allele']} "
        f"filled_pmid={before['n_filled_pmid']}"
    )

    panel = load_panel(variants)
    evidence_frame = load_evidence(evidence)
    audit_frame = load_audit(audit)
    listed = collect_listed_alleles(panel, evidence_frame, audit_frame)
    rows = build_worklist(curation_frame, panel, listed)

    pmid_locations = discover_pmids(REPO_ROOT)
    pmid_checks = pubmed_esummary(list(pmid_locations))
    apply_pmid_checks(rows, pmid_checks)
    write_worklist(worklist_out, rows)

    # Re-read curation after worklist build; this script does not rewrite it.
    after_frame = load_curation(curation)
    after = {
        "n_rows": after_frame.height,
        "n_filled_allele": _count_filled(after_frame, "longevity_associated_allele"),
        "n_filled_pmid": _count_filled(after_frame, "source_pmid"),
    }
    typer.echo(
        "AFTER "
        f"rows={after['n_rows']} "
        f"filled_allele={after['n_filled_allele']} "
        f"filled_pmid={after['n_filled_pmid']}"
    )

    report = validator_report(rows)
    status: dict[str, Any] = {
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git_commit": _git_commit(),
        "python": sys.version.split()[0],
        "polars": pl.__version__,
        "typer": typer.__version__,
        "before": before,
        "after": after,
        "worklist": {
            "path": _repo_relative(worklist_out),
            "n_rows": len(rows),
            "sha256": _sha256(worklist_out),
        },
        "inputs": {
            "curation": {"path": _repo_relative(curation), "sha256": _sha256(curation)},
            "variants": {"path": _repo_relative(variants), "sha256": _sha256(variants)},
            "evidence": {"path": _repo_relative(evidence), "sha256": _sha256(evidence)},
            "audit": {"path": _repo_relative(audit), "sha256": _sha256(audit)},
        },
        "pmids_found_in_repo": {
            pmid: {"paths": paths, "pmid_check": pmid_checks.get(pmid, "UNVERIFIED")}
            for pmid, paths in pmid_locations.items()
        },
        "rules": {
            "no_allele_direction_inference": True,
            "multi_allelic_keep_all_alts": True,
            "no_strand_resolve_from_allele_letters": True,
            "human_fill_fields_left_empty_unless_literal_in_curation": True,
        },
    }
    status_out.parent.mkdir(parents=True, exist_ok=True)
    status_out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    validator_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    typer.echo(f"wrote {_repo_relative(worklist_out)} rows={len(rows)}")
    typer.echo(f"wrote {_repo_relative(status_out)}")
    typer.echo(f"wrote {_repo_relative(validator_out)}")
    typer.echo(
        "validator "
        f"ready={report['n_ready_for_validator']} "
        f"missing={report['n_missing_by_field']}"
    )
    typer.echo(f"pmids_in_repo={len(pmid_locations)}")


if __name__ == "__main__":
    typer.run(main)
