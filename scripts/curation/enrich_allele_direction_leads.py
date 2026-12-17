#!/usr/bin/env python3
"""Second-pass secondary leads for allele-direction packets (Europe PMC + GWAS Catalog).

R14: never fill allele, studied allele, or direction from any source. GWAS Catalog
risk / effect alleles are stored only as labelled secondary leads
("secondary source, not an original-publication value"). Europe PMC hits are
literature leads for a human, not curation fills.

Does not rank papers. Does not edit ``longevity_allele_direction.csv``.
"""

from __future__ import annotations

import csv
import json
import re
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
from urllib.parse import urlencode

import polars as pl
import requests
import typer

from rogen_aging.config.loader import find_repo_root
from rogen_aging.longevity.allele_harmonize import is_palindromic

REPO_ROOT = find_repo_root()
DEFAULT_PANEL = REPO_ROOT / "data" / "processed" / "variants_47_input_v2.csv"
DEFAULT_CURATION = REPO_ROOT / "data" / "curation" / "longevity_allele_direction.csv"
DEFAULT_OUT_DIR = REPO_ROOT / "outputs" / "allele_direction_packets"
EXPECTED_N = 47

EUROPE_PMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPE_PMC_FULLTEXT = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/{source}/{pmcid}/fullTextXML"
)
GWAS_ASSOC_V2 = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"

MIN_INTERVAL_S = 1.0 / 3.0
REQUEST_TIMEOUT_S = 60.0
MAX_RETRIES = 4
EPMC_PAGE_SIZE = 25
GWAS_PAGE_SIZE = 100

LEAD_HAS = "has_leads"
LEAD_NONE = "no_leads_found"
LEAD_FAIL = "lookup_failed"
STRAND_FLAG = "needs_human_strand_check"
GWAS_SECONDARY_LABEL = "secondary source, not an original-publication value"

HttpGet = Callable[[str, dict[str, str] | None, dict[str, str] | None], requests.Response]


@dataclass
class EuropePmcLead:
    """One Europe PMC OA record retained after rsID filter."""

    pmid: str
    pmcid: str
    year: str
    journal: str
    title: str
    sentence_with_rsid: str
    source: str = "Europe PMC OA (secondary literature lead)"


@dataclass
class GwasCatalogLead:
    """One GWAS Catalog association row (secondary; not original publication)."""

    association_id: str
    pubmed_id: str
    accession_id: str
    reported_trait: str
    efo_traits: str
    p_value: str
    snp_effect_allele: str
    effect_allele: str
    label: str = GWAS_SECONDARY_LABEL


@dataclass
class VariantLeads:
    """Leads + lookup outcome for one panel rsID."""

    europepmc: list[EuropePmcLead] = field(default_factory=list)
    gwas: list[GwasCatalogLead] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)


class RateLimitedSession:
    """GET helper with a minimum interval between requests."""

    def __init__(
        self,
        *,
        min_interval_s: float = MIN_INTERVAL_S,
        session: requests.Session | None = None,
        sleeper: Callable[[float], None] = time.sleep,
        monotonic: Callable[[], float] = time.monotonic,
    ) -> None:
        self.min_interval_s = min_interval_s
        self.session = session or requests.Session()
        self._sleeper = sleeper
        self._monotonic = monotonic
        self._last: float | None = None

    def get(
        self,
        url: str,
        params: dict[str, str] | None = None,
        headers: dict[str, str] | None = None,
    ) -> requests.Response:
        if self._last is not None:
            wait = self.min_interval_s - (self._monotonic() - self._last)
            if wait > 0:
                self._sleeper(wait)
        response = self.session.get(
            url, params=params or {}, headers=headers or {}, timeout=REQUEST_TIMEOUT_S
        )
        self._last = self._monotonic()
        return response


def is_multi_allelic(alt: str) -> bool:
    text = alt.strip()
    if not text:
        return False
    return "," in text or "|" in text or "/" in text


def needs_human_strand_check(ref: str, alt: str) -> bool:
    return is_multi_allelic(alt) or is_palindromic(ref, alt)


def _request_with_retries(
    http_get: HttpGet,
    url: str,
    *,
    params: dict[str, str] | None = None,
    headers: dict[str, str] | None = None,
) -> requests.Response:
    last_error: Exception | None = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            response = http_get(url, params, headers)
            if response.status_code in {429, 500, 502, 503, 504}:
                raise requests.HTTPError(
                    f"HTTP {response.status_code} for {url}?{urlencode(params or {})}",
                    response=response,
                )
            response.raise_for_status()
            return response
        except (requests.RequestException, requests.HTTPError) as exc:
            last_error = exc
            if attempt == MAX_RETRIES:
                break
            time.sleep(min(8.0, 0.5 * (2 ** (attempt - 1))))
    assert last_error is not None
    raise last_error


def _sentence_with_rsid(text: str, rsid: str) -> str | None:
    if not text:
        return None
    pattern = re.compile(re.escape(rsid), re.IGNORECASE)
    if not pattern.search(text):
        return None
    parts = re.split(r"(?<=[.!?])\s+", text)
    for part in parts:
        if pattern.search(part):
            return " ".join(part.split())
    return " ".join(text.split())


def _text_content(node: ET.Element | None) -> str:
    if node is None:
        return ""
    return "".join(node.itertext()).strip()


def europepmc_search_oa(http_get: HttpGet, rsid: str) -> list[dict[str, Any]]:
    """Search Europe PMC for OPEN_ACCESS records mentioning the rsID."""
    params = {
        "query": f"{rsid} AND (OPEN_ACCESS:Y)",
        "format": "json",
        "resultType": "core",
        "pageSize": str(EPMC_PAGE_SIZE),
    }
    response = _request_with_retries(http_get, EUROPE_PMC_SEARCH, params=params)
    payload = response.json()
    results = ((payload.get("resultList") or {}).get("result")) or []
    return [r for r in results if isinstance(r, dict)]


def europepmc_fulltext_mentions_rsid(
    http_get: HttpGet, *, source: str, pmcid: str, rsid: str
) -> str | None:
    """Fetch OA fullTextXML; return a sentence with rsID, or None if absent/unavailable."""
    if not pmcid:
        return None
    pmc = pmcid if pmcid.upper().startswith("PMC") else f"PMC{pmcid}"
    url = EUROPE_PMC_FULLTEXT.format(source=source or "PMC", pmcid=pmc)
    try:
        response = _request_with_retries(http_get, url)
    except requests.RequestException:
        return None
    try:
        root = ET.fromstring(response.text)
    except ET.ParseError:
        return _sentence_with_rsid(response.text, rsid)
    return _sentence_with_rsid(_text_content(root), rsid)


def collect_europepmc_leads(
    http_get: HttpGet, rsid: str, *, max_fulltext_fetches: int = 3
) -> list[EuropePmcLead]:
    """Retain OA hits whose title, abstract, or OA full text contains the rsID.

    Title/abstract filter first (same honesty rule as PubMed packets). OA full
    text is checked for at most ``max_fulltext_fetches`` non-matching candidates
    per variant so a large OA hit list cannot explode the request budget.
    """
    leads: list[EuropePmcLead] = []
    seen: set[str] = set()
    fulltext_fetches = 0
    for row in europepmc_search_oa(http_get, rsid):
        pmid = str(row.get("pmid") or row.get("id") or "").strip()
        pmcid = str(row.get("pmcid") or "").strip()
        title = str(row.get("title") or "").strip()
        abstract = str(row.get("abstractText") or "").strip()
        year = str(row.get("pubYear") or "").strip()
        journal = str(row.get("journalTitle") or "")
        journal_info = row.get("journalInfo")
        if isinstance(journal_info, dict):
            nested = journal_info.get("journal")
            if isinstance(nested, dict) and nested.get("title"):
                journal = str(nested["title"])
            elif journal_info.get("journalTitle"):
                journal = str(journal_info["journalTitle"])
        sentence = _sentence_with_rsid(title, rsid) or _sentence_with_rsid(abstract, rsid)
        if sentence is None and pmcid and fulltext_fetches < max_fulltext_fetches:
            fulltext_fetches += 1
            sentence = europepmc_fulltext_mentions_rsid(
                http_get, source="PMC", pmcid=pmcid, rsid=rsid
            )
        if sentence is None:
            continue
        key = pmid or pmcid or title
        if key in seen:
            continue
        seen.add(key)
        leads.append(
            EuropePmcLead(
                pmid=pmid,
                pmcid=pmcid,
                year=year,
                journal=journal or "unknown",
                title=title or "unknown",
                sentence_with_rsid=sentence,
            )
        )
    return leads


def collect_gwas_catalog_leads(http_get: HttpGet, rsid: str) -> list[GwasCatalogLead]:
    """Fetch GWAS Catalog v2 associations for one rsID (secondary leads only)."""
    params = {"rs_id": rsid, "size": str(GWAS_PAGE_SIZE), "page": "0"}
    headers = {"Accept": "application/json"}
    response = _request_with_retries(http_get, GWAS_ASSOC_V2, params=params, headers=headers)
    payload = response.json()
    embedded = payload.get("_embedded") or {}
    associations = embedded.get("associations") or []
    leads: list[GwasCatalogLead] = []
    for row in associations:
        if not isinstance(row, dict):
            continue
        effect_list = row.get("snp_effect_allele") or []
        effect_join = (
            ";".join(str(x) for x in effect_list)
            if isinstance(effect_list, list)
            else str(effect_list)
        )
        allele_objs = row.get("snp_allele") or []
        alleles: list[str] = []
        if isinstance(allele_objs, list):
            for obj in allele_objs:
                if isinstance(obj, dict) and obj.get("effect_allele"):
                    alleles.append(str(obj["effect_allele"]))
        efo = row.get("efo_traits") or []
        efo_text = ";".join(
            str(item.get("efo_trait") or item.get("efo_id") or "")
            for item in efo
            if isinstance(item, dict)
        )
        reported = row.get("reported_trait") or []
        if isinstance(reported, list):
            reported_text = ";".join(str(x) for x in reported)
        else:
            reported_text = str(reported)
        leads.append(
            GwasCatalogLead(
                association_id=str(row.get("association_id") or ""),
                pubmed_id=str(row.get("pubmed_id") or ""),
                accession_id=str(row.get("accession_id") or ""),
                reported_trait=reported_text,
                efo_traits=efo_text,
                p_value=str(row.get("p_value") if row.get("p_value") is not None else ""),
                snp_effect_allele=effect_join,
                effect_allele=";".join(alleles),
            )
        )
    return leads


def lookup_leads(http_get: HttpGet, rsid: str) -> VariantLeads:
    """Lookup both secondary sources; network/HTTP errors → recorded, not zero-leads."""
    out = VariantLeads()
    try:
        out.europepmc = collect_europepmc_leads(http_get, rsid)
    except (requests.RequestException, ValueError, ET.ParseError, json.JSONDecodeError) as exc:
        out.errors.append(f"europepmc: {type(exc).__name__}: {exc}")
    try:
        out.gwas = collect_gwas_catalog_leads(http_get, rsid)
    except (requests.RequestException, ValueError, json.JSONDecodeError) as exc:
        out.errors.append(f"gwas_catalog: {type(exc).__name__}: {exc}")
    return out


def lead_status_for(
    *,
    n_pubmed: int,
    n_europepmc: int,
    n_gwas: int,
    errors: list[str],
) -> str:
    """Failed lookups are never recorded as no_leads_found."""
    if errors:
        return LEAD_FAIL
    if n_pubmed + n_europepmc + n_gwas > 0:
        return LEAD_HAS
    return LEAD_NONE


def append_leads_to_packet(
    path: Path,
    *,
    europepmc: list[EuropePmcLead],
    gwas: list[GwasCatalogLead],
    errors: list[str],
    lead_status: str,
) -> None:
    """Append secondary-lead sections to an existing packet markdown file."""
    existing = path.read_text(encoding="utf-8") if path.is_file() else ""
    # Drop a previous second-pass section if re-run.
    marker = "## Secondary leads (Europe PMC + GWAS Catalog)"
    if marker in existing:
        existing = existing.split(marker)[0].rstrip() + "\n"

    lines = [
        marker,
        "",
        f"- lead_status: `{lead_status}`",
        f"- n_europepmc_leads: {len(europepmc)}",
        f"- n_gwas_catalog_leads: {len(gwas)}",
        "",
        "### Europe PMC OA leads",
        "",
        "Label: secondary literature lead for a human. Not a curation fill (R14).",
        "",
    ]
    if not europepmc:
        lines.append("_No Europe PMC OA leads retained after rsID filter._")
        lines.append("")
    else:
        for hit in europepmc:
            lines.extend(
                [
                    f"#### PMID {hit.pmid or 'unknown'} / {hit.pmcid or 'no-PMC'}",
                    "",
                    f"- year: {hit.year or 'unknown'}",
                    f"- journal: {hit.journal or 'unknown'}",
                    f"- title: {hit.title}",
                    f"- sentence with rsID: {hit.sentence_with_rsid}",
                    f"- source label: {hit.source}",
                    "",
                ]
            )

    lines.extend(
        [
            "### GWAS Catalog leads",
            "",
            f"Risk / effect allele fields below are **{GWAS_SECONDARY_LABEL}**.",
            "Original publication is the sole source of truth for allele and direction (R14).",
            "",
        ]
    )
    if not gwas:
        lines.append("_No GWAS Catalog association leads returned._")
        lines.append("")
    else:
        for hit in gwas:
            lines.extend(
                [
                    f"#### Association {hit.association_id or 'unknown'}",
                    "",
                    f"- pubmed_id: {hit.pubmed_id or 'unknown'}",
                    f"- accession_id: {hit.accession_id or 'unknown'}",
                    f"- reported_trait: {hit.reported_trait or 'unknown'}",
                    f"- efo_traits: {hit.efo_traits or 'unknown'}",
                    f"- p_value: {hit.p_value or 'unknown'}",
                    f"- snp_effect_allele (secondary): {hit.snp_effect_allele or 'unknown'}",
                    f"- effect_allele (secondary): {hit.effect_allele or 'unknown'}",
                    f"- label: {hit.label}",
                    "",
                ]
            )

    if errors:
        lines.extend(["### Lookup errors", ""])
        for err in errors:
            lines.append(f"- `{err}`")
        lines.append("")

    lines.extend(
        [
            "## Notes",
            "",
            "- Secondary leads are not ranked.",
            "- Longevity allele / comparison / source_pmid in the curation worksheet stay empty.",
            "",
        ]
    )
    path.write_text(existing.rstrip() + "\n\n" + "\n".join(lines), encoding="utf-8")


def load_existing_index(path: Path) -> pl.DataFrame:
    assert path.is_file(), f"MISSING INPUT: {path}"
    frame = pl.read_csv(
        path,
        schema_overrides={
            "rsid": pl.Utf8,
            "n_candidate_papers": pl.Int64,
            "pmids": pl.Utf8,
            "status": pl.Utf8,
            "strand_flag": pl.Utf8,
        },
    )
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: index computed={frame.height} ground_truth={EXPECTED_N}"
    return frame


def write_enriched_index(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "rsid",
        "n_candidate_papers",
        "pmids",
        "status",
        "strand_flag",
        "n_europepmc_leads",
        "n_gwas_catalog_leads",
        "lead_status",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def lead_status_counts_from_index(path: Path) -> dict[str, int]:
    frame = pl.read_csv(path, schema_overrides={"lead_status": pl.Utf8})
    assert frame.height == EXPECTED_N
    counts = {LEAD_HAS: 0, LEAD_NONE: 0, LEAD_FAIL: 0}
    for value in frame["lead_status"].to_list():
        key = str(value)
        assert key in counts, f"STOP: unexpected lead_status {key!r} in {path}"
        counts[key] += 1
    return counts


def zero_leads_all_three_count(path: Path) -> int:
    """Count rows with zero PubMed + Europe PMC + GWAS leads (file-derived)."""
    frame = pl.read_csv(
        path,
        schema_overrides={
            "n_candidate_papers": pl.Int64,
            "n_europepmc_leads": pl.Int64,
            "n_gwas_catalog_leads": pl.Int64,
        },
    )
    zero = frame.filter(
        (pl.col("n_candidate_papers").fill_null(0) == 0)
        & (pl.col("n_europepmc_leads").fill_null(0) == 0)
        & (pl.col("n_gwas_catalog_leads").fill_null(0) == 0)
    )
    return zero.height


def run_second_pass(
    *,
    panel: pl.DataFrame,
    index: pl.DataFrame,
    out_dir: Path,
    http_get: HttpGet,
) -> tuple[Path, dict[str, int], int]:
    """Update packets + index for all 47 rows."""
    index_by_rsid = {str(r["rsid"]): r for r in index.to_dicts()}
    out_rows: list[dict[str, str]] = []
    for row in panel.iter_rows(named=True):
        rsid = str(row["rsid"])
        ref = str(row["ref"])
        alt = str(row["alt"])
        prior = index_by_rsid[rsid]
        strand = (
            STRAND_FLAG
            if needs_human_strand_check(ref, alt)
            else str(prior.get("strand_flag") or "")
        )
        if strand and strand != STRAND_FLAG:
            # Preserve prior needs_human_strand_check; never clear it.
            pass
        if needs_human_strand_check(ref, alt):
            strand = STRAND_FLAG

        leads = lookup_leads(http_get, rsid)
        n_pubmed = int(prior.get("n_candidate_papers") or 0)
        status = lead_status_for(
            n_pubmed=n_pubmed,
            n_europepmc=len(leads.europepmc),
            n_gwas=len(leads.gwas),
            errors=leads.errors,
        )
        packet_path = out_dir / f"{rsid}.md"
        append_leads_to_packet(
            packet_path,
            europepmc=leads.europepmc,
            gwas=leads.gwas,
            errors=leads.errors,
            lead_status=status,
        )
        out_rows.append(
            {
                "rsid": rsid,
                "n_candidate_papers": str(n_pubmed),
                "pmids": str(prior.get("pmids") or ""),
                "status": str(prior.get("status") or ""),
                "strand_flag": strand,
                "n_europepmc_leads": str(len(leads.europepmc)),
                "n_gwas_catalog_leads": str(len(leads.gwas)),
                "lead_status": status,
            }
        )
        typer.echo(
            f"{rsid}\tlead_status={status}\tepmc={len(leads.europepmc)}\t"
            f"gwas={len(leads.gwas)}\tpubmed={n_pubmed}\tstrand={strand or '-'}"
        )

    index_path = out_dir / "index.csv"
    write_enriched_index(index_path, out_rows)
    counts = lead_status_counts_from_index(index_path)
    zero_all = zero_leads_all_three_count(index_path)
    return index_path, counts, zero_all


def main(
    variants: Path = typer.Option(DEFAULT_PANEL, "--variants"),
    curation: Path = typer.Option(DEFAULT_CURATION, "--curation"),
    out_dir: Path = typer.Option(DEFAULT_OUT_DIR, "--out-dir"),
) -> None:
    """Second-pass Europe PMC + GWAS Catalog leads for existing packets."""
    assert variants.is_file(), f"MISSING INPUT: {variants}"
    assert curation.is_file(), f"MISSING INPUT: {curation}"
    index_path = out_dir / "index.csv"
    assert index_path.is_file(), f"MISSING INPUT: {index_path}"

    panel = pl.read_csv(
        variants,
        schema_overrides={
            "chrom": pl.Utf8,
            "pos": pl.Utf8,
            "ref": pl.Utf8,
            "alt": pl.Utf8,
            "rsid": pl.Utf8,
            "gene_symbol": pl.Utf8,
        },
    )
    assert (
        panel.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: panel computed={panel.height} ground_truth={EXPECTED_N}"
    curation_frame = pl.read_csv(curation)
    assert (
        curation_frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: curation computed={curation_frame.height} ground_truth={EXPECTED_N}"
    for col in ("longevity_associated_allele", "comparison", "source_pmid"):
        if col not in curation_frame.columns:
            continue
        nonempty = curation_frame.filter(
            pl.col(col).fill_null("").cast(pl.Utf8).str.strip_chars() != ""
        )
        assert (
            nonempty.height == 0
        ), f"STOP: curation column {col!r} already has values; second pass must not fill them"

    index = load_existing_index(index_path)
    session = RateLimitedSession()
    index_path, counts, zero_all = run_second_pass(
        panel=panel,
        index=index,
        out_dir=out_dir,
        http_get=session.get,
    )

    provenance = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "europe_pmc_search": EUROPE_PMC_SEARCH,
        "gwas_catalog_associations": GWAS_ASSOC_V2,
        "min_interval_s": MIN_INTERVAL_S,
        "lead_status_counts": counts,
        "zero_leads_all_three_sources": zero_all,
        "index": str(index_path),
        "note": (
            "Secondary leads only. GWAS effect alleles labelled as "
            f"'{GWAS_SECONDARY_LABEL}'. Curation allele/direction/PMID not filled."
        ),
    }
    (out_dir / "leads_run_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )

    typer.echo(f"index={index_path} rows={EXPECTED_N}")
    typer.echo(
        "lead_status_counts "
        f"has_leads={counts[LEAD_HAS]} "
        f"no_leads_found={counts[LEAD_NONE]} "
        f"lookup_failed={counts[LEAD_FAIL]}"
    )
    typer.echo(f"zero_leads_all_three_sources={zero_all}")


if __name__ == "__main__":
    typer.run(main)
