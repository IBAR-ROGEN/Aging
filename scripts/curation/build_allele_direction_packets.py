#!/usr/bin/env python3
"""Build PubMed evidence packets for the 47-variant longevity panel.

Prepares per-rsID candidate paper lists only. Does not fill allele, direction,
or PMID in the curation worksheet. Does not rank papers.

PubMed E-utilities are public; requests are capped at ≤3/s. The NCBI ``tool``
and ``email`` parameters use the project identity already recorded in
``pyproject.toml`` (no secrets, no API key required).
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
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

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
# Project authors email from pyproject.toml (already in-repo).
NCBI_TOOL = "rogen-aging-allele-direction-packets"
NCBI_EMAIL = "mitya@rogen.ai"
MIN_INTERVAL_S = 1.0 / 3.0
REQUEST_TIMEOUT_S = 60.0
MAX_RETRIES = 4
LONGEVITY_TERMS = (
    "longevity",
    "lifespan",
    "aging",
    "ageing",
    "centenarian",
    "healthy aging",
    "exceptional longevity",
)

STATUS_HAS = "has_candidates"
STATUS_NONE = "no_candidates_found"
STATUS_FAIL = "lookup_failed"
STRAND_FLAG = "needs_human_strand_check"

HttpGet = Callable[[str, dict[str, str]], requests.Response]


@dataclass(frozen=True)
class PaperHit:
    """One PubMed record that mentions the rsID in title or abstract."""

    pmid: str
    year: str
    journal: str
    title: str
    sentence_with_rsid: str


class RateLimitedSession:
    """GET helper that enforces a minimum interval between requests."""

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

    def get(self, url: str, params: dict[str, str]) -> requests.Response:
        if self._last is not None:
            wait = self.min_interval_s - (self._monotonic() - self._last)
            if wait > 0:
                self._sleeper(wait)
        response = self.session.get(url, params=params, timeout=REQUEST_TIMEOUT_S)
        self._last = self._monotonic()
        return response


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_panel(path: Path) -> pl.DataFrame:
    """Load the 47-variant panel and assert the ground-truth row count."""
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
        },
    )
    required = {"rsid", "gene_symbol", "ref", "alt"}
    missing = sorted(required - set(frame.columns))
    assert not missing, f"STOP: panel missing columns: {missing}"
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: computed={frame.height} ground_truth={EXPECTED_N}"
    return frame


def assert_curation_worksheet(path: Path, expected_rsids: list[str]) -> None:
    """Require the curation worksheet to exist with exactly the 47 panel rsIDs."""
    assert path.is_file(), f"MISSING INPUT: {path}"
    frame = pl.read_csv(path, schema_overrides={"rsid": pl.Utf8, "gene": pl.Utf8})
    assert "rsid" in frame.columns, f"STOP: curation missing rsid column: {path}"
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: curation computed={frame.height} ground_truth={EXPECTED_N}"
    got = [str(value) for value in frame["rsid"].to_list()]
    assert got == expected_rsids, (
        "STOP: curation rsid order/set disagrees with panel "
        f"(curation={got!r} panel={expected_rsids!r})"
    )


def is_multi_allelic(alt: str) -> bool:
    """True when the panel alt field encodes more than one alternate allele."""
    text = alt.strip()
    if not text:
        return False
    if "," in text or "|" in text or "/" in text:
        return True
    return False


def needs_human_strand_check(ref: str, alt: str) -> bool:
    """Flag multi-allelic sites and A/T or C/G palindromes for human review."""
    return is_multi_allelic(alt) or is_palindromic(ref, alt)


def build_search_term(rsid: str, gene: str) -> str:
    """PubMed query: rsID plus gene and longevity-related free-text terms."""
    longevity = " OR ".join(f'"{term}"' for term in LONGEVITY_TERMS)
    return f'{rsid} AND ("{gene}" OR {gene}) AND ({longevity})'


def _eutils_params(extra: dict[str, str]) -> dict[str, str]:
    params = {"tool": NCBI_TOOL, "email": NCBI_EMAIL}
    params.update(extra)
    return params


def _request_with_retries(http_get: HttpGet, url: str, params: dict[str, str]) -> requests.Response:
    last_error: Exception | None = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            response = http_get(url, params)
            if response.status_code in {429, 500, 502, 503, 504}:
                raise requests.HTTPError(
                    f"HTTP {response.status_code} for {url}?{urlencode(params)}",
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


def esearch_pmids(http_get: HttpGet, *, rsid: str, gene: str) -> list[str]:
    """Return PubMed IDs from esearch for one variant query."""
    params = _eutils_params(
        {
            "db": "pubmed",
            "retmode": "json",
            "retmax": "50",
            "term": build_search_term(rsid, gene),
        }
    )
    response = _request_with_retries(http_get, f"{EUTILS}/esearch.fcgi", params)
    payload = response.json()
    result = payload.get("esearchresult") or {}
    ids = result.get("idlist") or []
    return [str(pmid) for pmid in ids]


def _text_content(node: ET.Element | None) -> str:
    if node is None:
        return ""
    return "".join(node.itertext()).strip()


def _sentence_with_rsid(text: str, rsid: str) -> str | None:
    """Return the first sentence that contains the rsID (case-insensitive)."""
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


def parse_pubmed_xml(xml_text: str, rsid: str) -> list[PaperHit]:
    """Keep only records whose title or abstract contains the rsID."""
    root = ET.fromstring(xml_text)
    hits: list[PaperHit] = []
    for article in root.findall(".//PubmedArticle"):
        pmid = _text_content(article.find("./MedlineCitation/PMID"))
        if not pmid:
            continue
        title = _text_content(article.find(".//ArticleTitle"))
        abstract = _text_content(article.find(".//Abstract"))
        journal = _text_content(article.find(".//Journal/Title"))
        year = _text_content(article.find(".//Journal/JournalIssue/PubDate/Year"))
        if not year:
            medline_date = _text_content(
                article.find(".//Journal/JournalIssue/PubDate/MedlineDate")
            )
            match = re.search(r"(19|20)\d{2}", medline_date)
            year = match.group(0) if match else ""
        sentence = _sentence_with_rsid(title, rsid) or _sentence_with_rsid(abstract, rsid)
        if sentence is None:
            continue
        hits.append(
            PaperHit(
                pmid=pmid,
                year=year,
                journal=journal,
                title=title,
                sentence_with_rsid=sentence,
            )
        )
    return hits


def efetch_articles(http_get: HttpGet, pmids: list[str], rsid: str) -> list[PaperHit]:
    """Fetch PubMed XML for PMIDs and filter to rsID-in-title/abstract."""
    if not pmids:
        return []
    params = _eutils_params(
        {
            "db": "pubmed",
            "retmode": "xml",
            "id": ",".join(pmids),
        }
    )
    response = _request_with_retries(http_get, f"{EUTILS}/efetch.fcgi", params)
    return parse_pubmed_xml(response.text, rsid)


def lookup_variant(
    http_get: HttpGet,
    *,
    rsid: str,
    gene: str,
) -> tuple[str, list[PaperHit], str | None]:
    """Return (status, hits, error_message). Network failure → lookup_failed."""
    try:
        pmids = esearch_pmids(http_get, rsid=rsid, gene=gene)
        hits = efetch_articles(http_get, pmids, rsid)
    except (requests.RequestException, ValueError, ET.ParseError) as exc:
        return STATUS_FAIL, [], f"{type(exc).__name__}: {exc}"
    if hits:
        return STATUS_HAS, hits, None
    return STATUS_NONE, [], None


def write_packet_markdown(
    path: Path,
    *,
    rsid: str,
    gene: str,
    ref: str,
    alt: str,
    status: str,
    hits: list[PaperHit],
    error: str | None,
    strand_flag: str | None,
) -> None:
    """Write one per-rsID evidence packet (candidates only; no allele fill)."""
    lines = [
        f"# Allele-direction evidence packet: {rsid}",
        "",
        "Prepared candidates only. Allele / direction / curation PMID were **not** filled.",
        "",
        f"- gene: `{gene}`",
        f"- panel ref/alt: `{ref}` / `{alt}`",
        f"- status: `{status}`",
        f"- n_candidate_papers: {len(hits)}",
    ]
    if strand_flag:
        lines.append(f"- strand/multi-allelic flag: `{strand_flag}`")
    if error:
        lines.append(f"- error: `{error}`")
    lines.extend(["", "## Candidate papers", ""])
    if not hits:
        lines.append("_No candidate papers retained after title/abstract rsID check._")
    else:
        for hit in hits:
            lines.extend(
                [
                    f"### PMID {hit.pmid}",
                    "",
                    f"- year: {hit.year or 'unknown'}",
                    f"- journal: {hit.journal or 'unknown'}",
                    f"- title: {hit.title or 'unknown'}",
                    f"- sentence with rsID: {hit.sentence_with_rsid}",
                    "",
                ]
            )
    lines.extend(
        [
            "## Notes",
            "",
            "- Papers are not ranked.",
            "- Longevity allele / comparison / source_pmid in the curation worksheet stay empty.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def write_index_csv(path: Path, rows: list[dict[str, str]]) -> None:
    """Write the 47-row packet index."""
    fieldnames = ["rsid", "n_candidate_papers", "pmids", "status", "strand_flag"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def status_counts_from_index(path: Path) -> dict[str, int]:
    """Count status values from the written index file (acceptance print source)."""
    frame = pl.read_csv(path, schema_overrides={"status": pl.Utf8})
    assert (
        frame.height == EXPECTED_N
    ), f"ROW COUNT DISAGREES: index computed={frame.height} ground_truth={EXPECTED_N}"
    counts = {STATUS_HAS: 0, STATUS_NONE: 0, STATUS_FAIL: 0}
    for value in frame["status"].to_list():
        key = str(value)
        assert key in counts, f"STOP: unexpected status {key!r} in {path}"
        counts[key] += 1
    return counts


def run_packets(
    *,
    panel: pl.DataFrame,
    out_dir: Path,
    http_get: HttpGet,
) -> tuple[Path, dict[str, int]]:
    """Build packets + index for every panel row."""
    out_dir.mkdir(parents=True, exist_ok=True)
    index_rows: list[dict[str, str]] = []
    for row in panel.iter_rows(named=True):
        rsid = str(row["rsid"])
        gene = str(row["gene_symbol"])
        ref = str(row["ref"])
        alt = str(row["alt"])
        strand = STRAND_FLAG if needs_human_strand_check(ref, alt) else ""
        status, hits, error = lookup_variant(http_get, rsid=rsid, gene=gene)
        packet_path = out_dir / f"{rsid}.md"
        write_packet_markdown(
            packet_path,
            rsid=rsid,
            gene=gene,
            ref=ref,
            alt=alt,
            status=status,
            hits=hits,
            error=error,
            strand_flag=strand or None,
        )
        index_rows.append(
            {
                "rsid": rsid,
                "n_candidate_papers": str(len(hits)),
                "pmids": ";".join(hit.pmid for hit in hits),
                "status": status,
                "strand_flag": strand,
            }
        )
        typer.echo(f"{rsid}\t{status}\tn={len(hits)}\tstrand={strand or '-'}")

    index_path = out_dir / "index.csv"
    write_index_csv(index_path, index_rows)
    counts = status_counts_from_index(index_path)
    return index_path, counts


def main(
    variants: Path = typer.Option(DEFAULT_PANEL, "--variants", help="47-variant panel CSV."),
    curation: Path = typer.Option(
        DEFAULT_CURATION,
        "--curation",
        help="Existing longevity_allele_direction.csv (must stay unfilled).",
    ),
    out_dir: Path = typer.Option(
        DEFAULT_OUT_DIR,
        "--out-dir",
        help="Directory for per-rsID packets and index.csv (gitignored).",
    ),
) -> None:
    """Prepare allele-direction evidence packets for all 47 panel variants."""
    panel = load_panel(variants)
    rsids = [str(value) for value in panel["rsid"].to_list()]
    assert_curation_worksheet(curation, rsids)

    # Refuse to proceed if curation alleles/PMIDs were filled (this script must not fill them).
    curation_frame = pl.read_csv(
        curation,
        schema_overrides={
            "longevity_associated_allele": pl.Utf8,
            "comparison": pl.Utf8,
            "source_pmid": pl.Utf8,
        },
    )
    for col in ("longevity_associated_allele", "comparison", "source_pmid"):
        if col not in curation_frame.columns:
            continue
        nonempty = curation_frame.filter(pl.col(col).fill_null("").str.strip_chars() != "")
        assert nonempty.height == 0, (
            f"STOP: curation column {col!r} already has values; "
            "this script prepares packets only and must not fill alleles/direction/PMID"
        )

    session = RateLimitedSession()
    index_path, counts = run_packets(panel=panel, out_dir=out_dir, http_get=session.get)

    provenance = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "panel": {"path": str(variants), "sha256": _sha256(variants), "n": EXPECTED_N},
        "curation": {"path": str(curation), "sha256": _sha256(curation)},
        "ncbi_tool": NCBI_TOOL,
        "ncbi_email": NCBI_EMAIL,
        "min_interval_s": MIN_INTERVAL_S,
        "status_counts": counts,
        "index": str(index_path),
        "note": (
            "Packets list candidate PMIDs only. Curation allele/direction/PMID not filled. "
            "Failed lookups use status lookup_failed, never no_candidates_found."
        ),
    }
    (out_dir / "run_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )

    typer.echo(f"index={index_path} rows={EXPECTED_N}")
    typer.echo(
        "status_counts "
        f"has_candidates={counts[STATUS_HAS]} "
        f"no_candidates_found={counts[STATUS_NONE]} "
        f"lookup_failed={counts[STATUS_FAIL]}"
    )


if __name__ == "__main__":
    typer.run(main)
