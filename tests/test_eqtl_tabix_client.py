"""Unit tests for EqtlTabixClient using a local tabix fixture (no network)."""

from __future__ import annotations

from pathlib import Path

import pytest

from rogen_aging.eqtl.client import (
    OBSERVED_SUMSTATS_HEADER,
    PAIR_STATUSES,
    RESOURCE_ASSEMBLY,
    VARIANT_ALLELE_STATUSES,
    DatasetRef,
    EqtlTabixClient,
    PanelVariant,
)
from rogen_aging.eqtl.stats import benjamini_hochberg, summarize_significant_counts

_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "eqtl_tabix"
_BUILD = _FIXTURE_DIR / "build_fixture.py"


@pytest.fixture(scope="module")
def fixture_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    import importlib.util

    spec = importlib.util.spec_from_file_location("eqtl_tabix_build_fixture", _BUILD)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    out = tmp_path_factory.mktemp("eqtl_tabix_fixture")
    mod.build(out)
    return out


@pytest.fixture(scope="module")
def fixture_gz(fixture_dir: Path) -> Path:
    return fixture_dir / "fixture.all.tsv.gz"


@pytest.fixture
def client(tmp_path: Path) -> EqtlTabixClient:
    return EqtlTabixClient(cache_dir=tmp_path / "cache", min_interval_s=0.0, max_retries=3)


def test_observed_header_has_required_columns() -> None:
    cols = OBSERVED_SUMSTATS_HEADER.split("\t")
    for name in ("chromosome", "position", "ref", "alt", "pvalue", "beta", "gene_id"):
        assert name in cols


def test_resource_assembly_is_grch38() -> None:
    assert RESOURCE_ASSEMBLY == "GRCh38"


def test_check_assembly_stops_on_mismatch(client: EqtlTabixClient) -> None:
    with pytest.raises(RuntimeError, match="ASSEMBLY MISMATCH"):
        client.check_assembly("GRCh37")
    client.check_assembly("GRCh38")


def test_local_tabix_fetch_and_parse(
    client: EqtlTabixClient, fixture_dir: Path, fixture_gz: Path
) -> None:
    header = (fixture_dir / "header.txt").read_text(encoding="utf-8").strip()
    body = client.local_tabix_query(tabix_path=fixture_gz, chrom="1", pos=100)
    assert "chr1_100_A_G" in body
    assert "chr1_100_A_T" in body  # raw body includes other allele
    variant = PanelVariant(rsid="rsTEST", chrom="1", pos=100, ref="A", alt="G", gene_symbol="GENE1")
    dataset = DatasetRef(
        dataset_id="QTD_FIXTURE",
        study_id="QTS_FIXTURE",
        study_label="Fixture",
        tissue_label="brain (fixture)",
        quant_method="ge",
        sample_size="10",
    )
    rows = client.parse_tabix_rows(header=header, body=body, variant=variant, dataset=dataset)
    # Only allele-set matches {A,G}; A/T dropped.
    assert len(rows) == 2
    assert {r["eqtl_alt_allele"] for r in rows} == {"G", "A"}
    assert all(r["tissue"] == "brain (fixture)" for r in rows)
    assert all(r["fdr_correction"] == "within-query Benjamini-Hochberg" for r in rows)
    with_bh = client.apply_bh_within_query(rows)
    assert all(r["fdr_bh"] != "" for r in with_bh)
    # Smaller p gets smaller or equal q.
    by_p = sorted(with_bh, key=lambda r: float(r["pvalue"]))
    assert float(by_p[0]["fdr_bh"]) <= float(by_p[1]["fdr_bh"])


def test_allele_not_represented_status(
    client: EqtlTabixClient, fixture_dir: Path, fixture_gz: Path
) -> None:
    header = (fixture_dir / "header.txt").read_text(encoding="utf-8").strip()
    body = client.local_tabix_query(tabix_path=fixture_gz, chrom="1", pos=100)
    variant = PanelVariant(rsid="rsTEST", chrom="1", pos=100, ref="A", alt="C", gene_symbol="X")
    dataset = DatasetRef(
        dataset_id="QTD_FIXTURE",
        study_id="QTS_FIXTURE",
        study_label="Fixture",
        tissue_label="blood",
        quant_method="ge",
        sample_size="10",
    )
    rows = client.parse_tabix_rows(header=header, body=body, variant=variant, dataset=dataset)
    assert rows == []
    # Simulate: pair returned data at site, but allele C not in {A,G} matches.
    from rogen_aging.eqtl.client import QueryPairResult

    pair = QueryPairResult(
        dataset_id="QTD_FIXTURE",
        rsid="rsTEST",
        status="returned",
        cache_hit=False,
        cache_path="",
        file_url="",
        region="1:100-100",
        body=body,
        header=header,
        error="",
    )
    status = client.variant_allele_status(
        pair_results=[pair], association_rows=rows, allele="C"
    )
    assert status == "allele not represented in resource"
    assert status in VARIANT_ALLELE_STATUSES


def test_variant_absent_status(client: EqtlTabixClient) -> None:
    from rogen_aging.eqtl.client import QueryPairResult

    pairs = [
        QueryPairResult(
            dataset_id="QTD1",
            rsid="rsX",
            status="no data",
            cache_hit=False,
            cache_path="",
            file_url="",
            region="1:1-1",
            body="",
            header="",
            error="",
        )
    ]
    status = client.variant_allele_status(pair_results=pairs, association_rows=[], allele="A")
    assert status == "variant absent from all datasets"


def test_query_failed_never_ns(client: EqtlTabixClient) -> None:
    from rogen_aging.eqtl.client import QueryPairResult

    pairs = [
        QueryPairResult(
            dataset_id="QTD1",
            rsid="rsX",
            status="error",
            cache_hit=False,
            cache_path="",
            file_url="",
            region="1:1-1",
            body="",
            header="",
            error="TimeoutError: timed out",
        )
    ]
    status = client.variant_allele_status(pair_results=pairs, association_rows=[], allele="A")
    assert status == "query failed"
    assert status != "no significant association"


def test_bh_and_counts() -> None:
    q = benjamini_hochberg([0.001, 0.01, 0.5, None])
    assert q[0] is not None and q[0] <= q[1] <= 1.0  # type: ignore[operator]
    assert q[3] is None
    rows = [
        {
            "canonical_rsid": "rs1",
            "gene_id": "ENSG1",
            "egene_symbol": "HOST",
            "fdr_bh": "0.01",
            "is_cis_to_annotated_gene": "Y",
        },
        {
            "canonical_rsid": "rs1",
            "gene_id": "ENSG2",
            "egene_symbol": "OTHER",
            "fdr_bh": "0.2",
            "is_cis_to_annotated_gene": "N",
        },
        {
            "canonical_rsid": "rs2",
            "gene_id": "ENSG3",
            "egene_symbol": "HOST2",
            "fdr_bh": "0.001",
            "is_cis_to_annotated_gene": "N",
        },
    ]
    summary = summarize_significant_counts(
        rows, host_gene_by_rsid={"rs1": "HOST", "rs2": "HOST2"}
    )
    assert summary["n_significant_variants"] == 2
    assert summary["n_host_genes_of_significant_variants"] == 2
    assert summary["n_distinct_egenes"] == 2  # HOST and HOST2 (OTHER not sig)
    assert summary["fdr_scope"].startswith("within-query")


def test_resolve_gtex_ge_from_metadata_shape(client: EqtlTabixClient, tmp_path: Path) -> None:
    # Tiny synthetic metadata — no hard-coded production QTD list.
    table = tmp_path / "meta.tsv"
    table.write_text(
        "study_id\tdataset_id\tstudy_label\tsample_group\ttissue_id\t"
        "tissue_label\tcondition_label\tsample_size\tquant_method\tpmid\tstudy_type\n"
        "QTS1\tQTD_BRAIN\tGTEx\tbrain_x\tUBERON_1\tbrain (cortex)\tnaive\t10\tge\t1\tbulk\n"
        "QTS1\tQTD_BLOOD\tGTEx\tblood\tUBERON_2\tblood\tnaive\t20\tge\t1\tbulk\n"
        "QTS1\tQTD_FAT\tGTEx\tadipose\tUBERON_3\tadipose\tnaive\t30\tge\t1\tbulk\n"
        "QTS1\tQTD_EXON\tGTEx\tblood\tUBERON_2\tblood\tnaive\t20\texon\t1\tbulk\n"
        "QTS2\tQTD_OTHER\tOther\tblood\tUBERON_2\tblood\tnaive\t20\tge\t1\tbulk\n",
        encoding="utf-8",
    )
    meta = client.load_metadata_table(table)
    ge = client.resolve_gtex_ge_datasets(meta)
    assert [d.dataset_id for d in ge] == ["QTD_BLOOD", "QTD_BRAIN", "QTD_FAT"]
    subset = client.brain_and_blood_subset(ge)
    assert [d.dataset_id for d in subset] == ["QTD_BLOOD", "QTD_BRAIN"]


def test_pair_status_vocabulary() -> None:
    assert set(PAIR_STATUSES) == {"returned", "no data", "error"}


def test_cis_only_host_gene(client: EqtlTabixClient) -> None:
    assert client._cis_flag("CAMTA1", gene_id="ENSG1", egene_symbol="CAMTA1") == "Y"
    assert client._cis_flag("CAMTA1", gene_id="ENSG1", egene_symbol="OTHER") == "N"
    assert client._cis_flag("", gene_id="ENSG1", egene_symbol="") == "N"
