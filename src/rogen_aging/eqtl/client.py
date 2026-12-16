"""Tabix client for eQTL Catalogue FTP sumstats (no REST).

Public surface mirrors the previous catalogue access helpers used by
``scripts/eqtl/query_eqtl_catalogue.py``: pair query, cache path, file URL,
row parse, rate limit, and dataset resolution — implemented here as
``EqtlTabixClient`` so live access goes through pysam tabix on FTP paths.

Overnight note (2026-12-17): re-landed on ``overnight/2026-12-17`` for a
self-contained branch. Prior location recorded in ``docs/where_is_what.md``
(``origin/feature/eqtl-tabix-client`` @ ``7f4bff0``). No eQTL Catalogue REST.
"""

from __future__ import annotations

import gzip
import io
import json
import logging
import re
import ssl
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal, cast
from urllib.parse import urlparse

import certifi
import polars as pl
import pysam

from rogen_aging.eqtl.stats import benjamini_hochberg

LOG = logging.getLogger(__name__)

# Supported access only (REST is deprecated / gone).
FTP_SUMSTATS_BASE = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/"
METADATA_R7_URL = (
    "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/"
    "master/data_tables/dataset_metadata_r7.tsv"
)
COLUMNS_MD_URL = (
    "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/"
    "master/tabix/Columns.md"
)
# dataset_metadata_r7.tsv has no assembly column; Columns.md states GRCh38 for
# chromosome / position / alleles. One assembly for the whole resource.
RESOURCE_ASSEMBLY = "GRCh38"
MIN_REQUEST_INTERVAL_S = 2.0
DEFAULT_MAX_RETRIES = 4
DEFAULT_TIMEOUT_S = 120.0
FDR_THRESHOLD = 0.05

# Pair-level statuses written to cache meta (downstream pair-status TSV).
PairStatus = Literal["returned", "no data", "error"]
PAIR_STATUSES: tuple[str, ...] = ("returned", "no data", "error")

# Per variant × allele statuses (never blank / null).
VARIANT_ALLELE_STATUSES: tuple[str, ...] = (
    "allele not represented in resource",
    "variant absent from all datasets",
    "no significant association",
    "significant",
    "query failed",
)

# Association table schema reused by downstream scripts.
ASSOCIATION_COLUMNS: tuple[str, ...] = (
    "canonical_rsid",
    "eqtl_alt_allele",
    "tissue",
    "dataset_id",
    "n_samples",
    "gene_id",
    "egene_symbol",
    "is_cis_to_annotated_gene",
    "beta",
    "se",
    "pvalue",
    "fdr_bh",
    "maf",
    "median_tpm",
)

# Observed live header from QTD000356.all.tsv.gz (printed before parser finalization).
OBSERVED_SUMSTATS_HEADER = (
    "molecular_trait_id\tchromosome\tposition\tref\talt\tvariant\tma_samples\t"
    "maf\tpvalue\tbeta\tse\ttype\tac\tan\tr2\tmolecular_trait_object_id\t"
    "gene_id\tmedian_tpm\trsid"
)

PRIMARY_ASSEMBLY_CHROMS = frozenset({str(i) for i in range(1, 23)} | {"X", "Y", "MT", "M"})


@dataclass(frozen=True)
class PanelVariant:
    """One panel variant with primary-assembly GRCh38 coordinates."""

    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    gene_symbol: str = ""


@dataclass(frozen=True)
class DatasetRef:
    """One catalogue dataset with study folder for the FTP sumstats path."""

    dataset_id: str
    study_id: str
    study_label: str
    tissue_label: str
    quant_method: str
    sample_size: str
    file_type: str = ".all.tsv.gz"


@dataclass(frozen=True)
class QueryPairResult:
    """Result of one variant × dataset tabix query (cached after every attempt)."""

    dataset_id: str
    rsid: str
    status: PairStatus
    cache_hit: bool
    cache_path: str
    file_url: str
    region: str
    body: str
    header: str
    error: str
    attempts: int = 1


class RateLimiter:
    """Enforce at most one network request every ``interval_s`` seconds."""

    def __init__(self, interval_s: float = MIN_REQUEST_INTERVAL_S) -> None:
        self.interval_s = float(interval_s)
        self._last = 0.0

    def wait(self) -> None:
        now = time.monotonic()
        delay = self.interval_s - (now - self._last)
        if delay > 0:
            time.sleep(delay)
        self._last = time.monotonic()


class EqtlTabixClient:
    """eQTL Catalogue sumstats access via pysam tabix on FTP HTTPS/HTTP paths.

    Public methods parallel the previous script helpers: ``file_url``,
    ``cache_path``, ``query_pair``, ``parse_tabix_rows``, ``fetch_header``,
    dataset resolution, and within-query BH labelling.
    """

    def __init__(
        self,
        cache_dir: Path,
        *,
        ftp_sumstats_base: str = FTP_SUMSTATS_BASE,
        min_interval_s: float = MIN_REQUEST_INTERVAL_S,
        max_retries: int = DEFAULT_MAX_RETRIES,
        timeout_s: float = DEFAULT_TIMEOUT_S,
        resource_assembly: str = RESOURCE_ASSEMBLY,
        user_agent: str = (
            "rogen-aging-eqtl-tabix/1.0 (ROGEN; academic research; eQTL Catalogue FTP)"
        ),
    ) -> None:
        if max_retries < 3 or max_retries > 4:
            raise ValueError("max_retries must be 3 or 4")
        try:
            import pysam as _pysam  # noqa: F401
        except ImportError as exc:  # pragma: no cover
            raise RuntimeError(
                "MISSING TOOL: pysam (and/or tabix). Install with "
                "`uv add pysam` / `uv sync --extra seq`. "
                "Do not use a pure-Python tabix replacement."
            ) from exc
        self.cache_dir = Path(cache_dir)
        self.ftp_sumstats_base = ftp_sumstats_base.rstrip("/") + "/"
        self.max_retries = max_retries
        self.timeout_s = timeout_s
        self.resource_assembly = resource_assembly
        self.user_agent = user_agent
        self.limiter = RateLimiter(min_interval_s)
        self._headers_by_dataset: dict[str, str] = {}

    # --- dataset / assembly -------------------------------------------------

    @staticmethod
    def load_metadata_table(path: Path) -> pl.DataFrame:
        """Load ``dataset_metadata_r7.tsv`` (or a local copy)."""
        if not path.is_file():
            raise FileNotFoundError(f"MISSING INPUT: {path}")
        frame = pl.read_csv(path, separator="\t", infer_schema_length=0)
        required = {"study_id", "dataset_id", "study_label", "quant_method", "tissue_label"}
        missing = sorted(required - set(frame.columns))
        if missing:
            raise ValueError(f"metadata missing columns: {missing}")
        return frame

    @staticmethod
    def resolve_gtex_ge_datasets(metadata: pl.DataFrame) -> list[DatasetRef]:
        """Resolve GTEx ``quant_method==ge`` datasets from metadata (no hard-coded IDs)."""
        ge = metadata.filter(
            (pl.col("study_label") == "GTEx") & (pl.col("quant_method") == "ge")
        ).sort("dataset_id")
        rows: list[DatasetRef] = []
        for row in ge.iter_rows(named=True):
            file_type = ".all.tsv.gz"
            rows.append(
                DatasetRef(
                    dataset_id=str(row["dataset_id"]),
                    study_id=str(row["study_id"]),
                    study_label=str(row["study_label"]),
                    tissue_label=str(row["tissue_label"]),
                    quant_method=str(row["quant_method"]),
                    sample_size=str(row.get("sample_size", "")),
                    file_type=file_type,
                )
            )
        return rows

    @staticmethod
    def brain_and_blood_subset(datasets: list[DatasetRef]) -> list[DatasetRef]:
        """Filter to brain* tissues plus whole blood (earlier-run tissue set)."""
        out: list[DatasetRef] = []
        for d in datasets:
            label = d.tissue_label.lower()
            if label.startswith("brain") or label == "blood":
                out.append(d)
        return out

    def check_assembly(self, panel_assembly: str) -> None:
        """Stop when the panel assembly differs from the resource assembly."""
        panel = panel_assembly.strip()
        resource = self.resource_assembly.strip()
        if panel != resource:
            raise RuntimeError(
                "ASSEMBLY MISMATCH: refusing silent liftover.\n"
                f"  panel_assembly={panel!r}\n"
                f"  resource_assembly={resource!r} "
                "(from eQTL Catalogue Columns.md / resource docs; "
                "dataset_metadata_r7.tsv has no assembly column)"
            )

    # --- URL / cache / region -----------------------------------------------

    def file_url(self, dataset: DatasetRef) -> str:
        """HTTPS/HTTP sumstats URL for ``sumstats/<study>/<dataset>/<dataset>.all.tsv.gz``."""
        qtd = dataset.dataset_id
        return f"{self.ftp_sumstats_base}{dataset.study_id}/{qtd}/{qtd}{dataset.file_type}"

    def cache_path(self, dataset_id: str, rsid: str) -> Path:
        """On-disk cache path for one dataset × rsid raw tabix body."""
        safe_rsid = re.sub(r"[^A-Za-z0-9_.-]+", "_", rsid)
        return self.cache_dir / f"{dataset_id}__{safe_rsid}.tsv"

    @staticmethod
    def region_string(variant: PanelVariant) -> str:
        return f"{variant.chrom}:{variant.pos}-{variant.pos}"

    @staticmethod
    def is_primary_assembly_chrom(chrom: str) -> bool:
        c = chrom.removeprefix("chr")
        return c in PRIMARY_ASSEMBLY_CHROMS

    # --- network primitives -------------------------------------------------

    def _ssl_context(self) -> ssl.SSLContext:
        """Use certifi CA bundle (system cert store may be incomplete)."""
        return ssl.create_default_context(cafile=certifi.where())

    def _http_get_bytes(self, url: str, *, byte_range: str | None = None) -> bytes:
        """GET with rate limit. Raises on network / HTTP errors."""
        self.limiter.wait()
        headers = {"User-Agent": self.user_agent}
        if byte_range is not None:
            headers["Range"] = f"bytes={byte_range}"
        request = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(
            request, timeout=self.timeout_s, context=self._ssl_context()
        ) as response:
            payload = response.read()
            return payload if isinstance(payload, bytes) else bytes(payload)

    def fetch_header(self, dataset: DatasetRef, *, force: bool = False) -> str:
        """Read the real first line of a remote ``.all.tsv.gz`` (rate-limited)."""
        if not force and dataset.dataset_id in self._headers_by_dataset:
            return self._headers_by_dataset[dataset.dataset_id]
        url = self.file_url(dataset)
        last_error = ""
        for attempt in range(1, self.max_retries + 1):
            try:
                raw = self._http_get_bytes(url, byte_range="0-262143")
                with gzip.GzipFile(fileobj=io.BytesIO(raw)) as handle:
                    header_line = handle.readline().decode("utf-8", errors="replace")
                header = header_line.rstrip("\n").rstrip("\r")
                if not header or "\t" not in header:
                    raise RuntimeError(f"truncated or empty header from {url}")
                self._headers_by_dataset[dataset.dataset_id] = header
                return header
            except (urllib.error.URLError, TimeoutError, OSError, EOFError, RuntimeError) as exc:
                last_error = f"{type(exc).__name__}: {exc}"
                if attempt < self.max_retries:
                    time.sleep(self.limiter.interval_s * (2 ** (attempt - 1)))
        raise RuntimeError(
            f"HEADER FETCH FAILED after {self.max_retries} tries: {url} ({last_error})"
        )

    def _tabix_fetch_body(self, url: str, chrom: str, pos: int) -> str:
        """Fetch data lines for ``chrom:pos`` via pysam (0-based half-open)."""
        self.limiter.wait()
        # pysam TabixFile.fetch uses 0-based half-open intervals.
        start0 = pos - 1
        end0 = pos
        # Remote opens download ``<basename>.tbi`` into cwd; remove afterwards.
        index_name = Path(urlparse(url).path).name + ".tbi"
        index_path = Path.cwd() / index_name
        tbx = pysam.TabixFile(url)
        try:
            lines = [row for row in tbx.fetch(chrom, start0, end0)]
        finally:
            tbx.close()
            if index_path.is_file():
                index_path.unlink()
        return "\n".join(lines) + ("\n" if lines else "")

    # --- query_pair (cached) ------------------------------------------------

    def query_pair(
        self,
        *,
        variant: PanelVariant,
        dataset: DatasetRef,
        header: str | None = None,
    ) -> QueryPairResult:
        """Query one variant × dataset; cache raw body + meta after every attempt."""
        if not self.is_primary_assembly_chrom(variant.chrom):
            path = self.cache_path(dataset.dataset_id, variant.rsid)
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            path.write_text("", encoding="utf-8")
            meta = {
                "status": "no data",
                "file_url": self.file_url(dataset),
                "region": self.region_string(variant),
                "header": header or "",
                "error": "non-primary-assembly contig skipped",
                "label": "live",
                "written_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            }
            path.with_suffix(path.suffix + ".meta.json").write_text(
                json.dumps(meta, indent=2) + "\n", encoding="utf-8"
            )
            return QueryPairResult(
                dataset_id=dataset.dataset_id,
                rsid=variant.rsid,
                status="no data",
                cache_hit=False,
                cache_path=str(path),
                file_url=meta["file_url"],
                region=meta["region"],
                body="",
                header=meta["header"],
                error=meta["error"],
                attempts=0,
            )

        path = self.cache_path(dataset.dataset_id, variant.rsid)
        meta_path = path.with_suffix(path.suffix + ".meta.json")
        url = self.file_url(dataset)
        region = self.region_string(variant)

        if path.is_file() and meta_path.is_file():
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            cached_status = str(meta["status"])
            if cached_status not in PAIR_STATUSES:
                raise ValueError(f"unknown cached pair status: {cached_status}")
            return QueryPairResult(
                dataset_id=dataset.dataset_id,
                rsid=variant.rsid,
                status=cast(PairStatus, cached_status),
                cache_hit=True,
                cache_path=str(path),
                file_url=url,
                region=region,
                body=path.read_text(encoding="utf-8"),
                header=str(meta.get("header") or header or ""),
                error=str(meta.get("error") or ""),
                attempts=int(meta.get("attempts") or 1),
            )

        body = ""
        error = ""
        live_status: PairStatus = "error"
        attempts = 0
        for attempt in range(1, self.max_retries + 1):
            attempts = attempt
            try:
                body = self._tabix_fetch_body(url, variant.chrom.removeprefix("chr"), variant.pos)
                live_status = "returned" if body.strip() else "no data"
                error = ""
                break
            except (OSError, ValueError, RuntimeError) as exc:
                # Network / timeout / truncated / tabix failures → query failed path.
                error = f"{type(exc).__name__}: {exc}"
                live_status = "error"
                body = ""
                if attempt < self.max_retries:
                    time.sleep(self.limiter.interval_s * (2 ** (attempt - 1)))

        hdr = header or self._headers_by_dataset.get(dataset.dataset_id, "")
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        path.write_text(body, encoding="utf-8")
        meta_out: dict[str, Any] = {
            "status": live_status,
            "file_url": url,
            "region": region,
            "header": hdr,
            "error": error,
            "label": "live",
            "attempts": attempts,
            "written_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        }
        meta_path.write_text(json.dumps(meta_out, indent=2) + "\n", encoding="utf-8")
        return QueryPairResult(
            dataset_id=dataset.dataset_id,
            rsid=variant.rsid,
            status=live_status,
            cache_hit=False,
            cache_path=str(path),
            file_url=url,
            region=region,
            body=body,
            header=hdr,
            error=error,
            attempts=attempts,
        )

    # --- parse / BH / allele status -----------------------------------------

    @staticmethod
    def alleles_match_panel(row_ref: str, row_alt: str, panel: PanelVariant) -> bool:
        return {row_ref.upper(), row_alt.upper()} == {panel.ref.upper(), panel.alt.upper()}

    def parse_tabix_rows(
        self,
        *,
        header: str,
        body: str,
        variant: PanelVariant,
        dataset: DatasetRef,
    ) -> list[dict[str, Any]]:
        """Parse tabix body into association-schema rows (allele-matched).

        Column names come from the real file header (or a fixture header).
        """
        if not body.strip():
            return []
        header_cols = header.strip().split("\t") if header.strip() else []
        if not header_cols:
            raise ValueError(
                "Missing sumstats header; fetch_header() before parse_tabix_rows. "
                f"See {COLUMNS_MD_URL}"
            )
        col_index = {name: i for i, name in enumerate(header_cols)}
        for name in ("chromosome", "position", "ref", "alt", "beta", "pvalue"):
            if name not in col_index:
                raise ValueError(
                    f"Catalogue header missing {name}; columns={header_cols}. "
                    f"See {COLUMNS_MD_URL}"
                )

        out: list[dict[str, Any]] = []
        for line in body.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < len(header_cols):
                parts = parts + [""] * (len(header_cols) - len(parts))

            def get(name: str, default: str = "") -> str:
                idx = col_index.get(name)
                if idx is None or idx >= len(parts):
                    return default
                return parts[idx]

            chrom = get("chromosome").removeprefix("chr")
            if not self.is_primary_assembly_chrom(chrom):
                continue
            pos_raw = get("position")
            if not pos_raw:
                continue
            pos = int(float(pos_raw))
            if chrom != variant.chrom.removeprefix("chr") or pos != variant.pos:
                continue
            row_ref = get("ref").upper()
            row_alt = get("alt").upper()
            if not self.alleles_match_panel(row_ref, row_alt, variant):
                continue
            gene_id = get("gene_id")
            egene_symbol = get("egene_symbol")  # usually absent in sumstats
            is_cis = self._cis_flag(variant.gene_symbol, gene_id=gene_id, egene_symbol=egene_symbol)
            out.append(
                {
                    "canonical_rsid": variant.rsid,
                    "eqtl_alt_allele": row_alt,
                    "tissue": dataset.tissue_label,
                    "dataset_id": dataset.dataset_id,
                    "n_samples": get("ma_samples") or get("an") or dataset.sample_size,
                    "gene_id": gene_id,
                    "egene_symbol": egene_symbol,
                    "is_cis_to_annotated_gene": is_cis,
                    "beta": get("beta"),
                    "se": get("se"),
                    "pvalue": get("pvalue"),
                    "fdr_bh": "",  # filled by apply_bh_within_query
                    "maf": get("maf"),
                    "median_tpm": get("median_tpm"),
                    "chrom": chrom,
                    "pos": pos,
                    "ref": row_ref,
                    "alt": row_alt,
                    "alt_matches_panel_alt": "Y" if row_alt == variant.alt.upper() else "N",
                    "fdr_correction": "within-query Benjamini-Hochberg",
                }
            )
        return out

    @staticmethod
    def _cis_flag(host_gene: str, *, gene_id: str, egene_symbol: str) -> str:
        """``Y`` only when eGene is the variant's own host gene; else ``N``."""
        host = host_gene.strip().upper()
        if not host:
            return "N"
        if egene_symbol.strip().upper() == host:
            return "Y"
        if gene_id.strip().upper() == host:
            return "Y"
        return "N"

    @staticmethod
    def apply_bh_within_query(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        """Attach BH q-values across returned rows only (within-query label)."""
        pvalues: list[float | None] = []
        for row in rows:
            raw = row.get("pvalue")
            try:
                pvalues.append(float(raw) if raw not in (None, "") else None)
            except (TypeError, ValueError):
                pvalues.append(None)
        qvalues = benjamini_hochberg(pvalues)
        updated: list[dict[str, Any]] = []
        for row, q in zip(rows, qvalues, strict=True):
            new_row = dict(row)
            new_row["fdr_bh"] = "" if q is None else f"{q:.6g}"
            new_row["fdr_correction"] = "within-query Benjamini-Hochberg"
            updated.append(new_row)
        return updated

    @staticmethod
    def variant_allele_status(
        *,
        pair_results: list[QueryPairResult],
        association_rows: list[dict[str, Any]],
        allele: str,
        fdr_threshold: float = FDR_THRESHOLD,
    ) -> str:
        """Status for one variant × allele across queried datasets (never blank)."""
        if any(r.status == "error" for r in pair_results):
            return "query failed"
        allele_u = allele.upper()
        allele_rows = [
            r for r in association_rows if str(r.get("eqtl_alt_allele", "")).upper() == allele_u
        ]
        any_returned_body = any(r.status == "returned" for r in pair_results)
        any_site_hit = any_returned_body  # tabix returned lines at chrom:pos
        if not any_site_hit and all(r.status == "no data" for r in pair_results):
            return "variant absent from all datasets"
        if any_site_hit and not allele_rows:
            # Site present in resource for some dataset, but this allele not among matches.
            return "allele not represented in resource"
        significant = False
        for row in allele_rows:
            fdr = row.get("fdr_bh")
            if fdr in (None, ""):
                continue
            if float(fdr) < fdr_threshold:
                significant = True
                break
        if significant:
            return "significant"
        if allele_rows:
            return "no significant association"
        return "variant absent from all datasets"

    @staticmethod
    def local_tabix_query(
        *,
        tabix_path: Path,
        chrom: str,
        pos: int,
    ) -> str:
        """Fetch from a local ``.tsv.gz`` + ``.tbi`` fixture (unit tests)."""
        if not tabix_path.is_file():
            raise FileNotFoundError(tabix_path)
        tbx = pysam.TabixFile(str(tabix_path))
        try:
            lines = [row for row in tbx.fetch(chrom.removeprefix("chr"), pos - 1, pos)]
        finally:
            tbx.close()
        return "\n".join(lines) + ("\n" if lines else "")


def download_metadata_r7(dest: Path, *, client: EqtlTabixClient | None = None) -> Path:
    """Download release-7 dataset metadata (GitHub raw; not the deprecated REST API)."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    limiter = client.limiter if client is not None else RateLimiter()
    limiter.wait()
    request = urllib.request.Request(
        METADATA_R7_URL,
        headers={"User-Agent": "rogen-aging-eqtl-tabix/1.0"},
    )
    ctx = ssl.create_default_context(cafile=certifi.where())
    with urllib.request.urlopen(request, timeout=DEFAULT_TIMEOUT_S, context=ctx) as response:
        dest.write_bytes(response.read())
    return dest


def http_url_is_ftp_ebi(url: str) -> bool:
    """True when URL targets the EBI eQTL FTP HTTP mirror (for egress checks)."""
    host = urlparse(url).hostname or ""
    return host.endswith("ebi.ac.uk")
