"""Mocked Europe PMC + GWAS Catalog tests for allele-direction second-pass leads."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any
from unittest.mock import MagicMock

import polars as pl
import pytest
import requests


def _load_leads() -> Any:
    path = Path("scripts/curation/enrich_allele_direction_leads.py")
    name = "enrich_allele_direction_leads"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def leads() -> Any:
    return _load_leads()


def test_lead_status_failed_never_equals_no_leads(leads: Any) -> None:
    assert (
        leads.lead_status_for(n_pubmed=0, n_europepmc=0, n_gwas=0, errors=["boom"])
        == leads.LEAD_FAIL
    )
    assert leads.lead_status_for(n_pubmed=0, n_europepmc=0, n_gwas=0, errors=[]) == leads.LEAD_NONE
    assert leads.lead_status_for(n_pubmed=1, n_europepmc=0, n_gwas=0, errors=[]) == leads.LEAD_HAS
    assert leads.lead_status_for(n_pubmed=0, n_europepmc=2, n_gwas=0, errors=[]) == leads.LEAD_HAS
    assert leads.lead_status_for(n_pubmed=0, n_europepmc=0, n_gwas=3, errors=[]) == leads.LEAD_HAS


def test_gwas_effect_allele_labelled_secondary(leads: Any) -> None:
    payload = {
        "_embedded": {
            "associations": [
                {
                    "association_id": 1,
                    "pubmed_id": "999",
                    "accession_id": "GCST1",
                    "reported_trait": ["trait"],
                    "efo_traits": [{"efo_trait": "efo"}],
                    "p_value": 1e-8,
                    "snp_effect_allele": ["rs111-A"],
                    "snp_allele": [{"rs_id": "rs111", "effect_allele": "A"}],
                }
            ]
        }
    }
    response = MagicMock()
    response.status_code = 200
    response.json.return_value = payload
    response.raise_for_status = MagicMock()

    def http_get(
        url: str, params: dict[str, str] | None = None, headers: dict[str, str] | None = None
    ):
        return response

    rows = leads.collect_gwas_catalog_leads(http_get, "rs111")
    assert len(rows) == 1
    assert rows[0].effect_allele == "A"
    assert rows[0].label == leads.GWAS_SECONDARY_LABEL
    assert "original-publication" in rows[0].label


def test_europepmc_keeps_rsid_in_title(leads: Any) -> None:
    payload = {
        "resultList": {
            "result": [
                {
                    "pmid": "101",
                    "pmcid": "PMC1",
                    "title": "Variant rs111 and longevity",
                    "abstractText": "No id here",
                    "pubYear": "2020",
                    "journalTitle": "Aging",
                    "isOpenAccess": "Y",
                },
                {
                    "pmid": "102",
                    "pmcid": "PMC2",
                    "title": "Unrelated",
                    "abstractText": "Mentions rs999 only",
                    "pubYear": "2021",
                    "journalTitle": "Other",
                    "isOpenAccess": "Y",
                },
            ]
        }
    }
    response = MagicMock()
    response.status_code = 200
    response.json.return_value = payload
    response.raise_for_status = MagicMock()

    def http_get(
        url: str, params: dict[str, str] | None = None, headers: dict[str, str] | None = None
    ):
        # Full-text path should not be needed for title hit; if called, return empty.
        if "fullTextXML" in url:
            full = MagicMock()
            full.status_code = 200
            full.text = "<article></article>"
            full.raise_for_status = MagicMock()
            return full
        return response

    rows = leads.collect_europepmc_leads(http_get, "rs111")
    assert len(rows) == 1
    assert rows[0].pmid == "101"
    assert "rs111" in rows[0].sentence_with_rsid


def test_lookup_network_error_is_lookup_failed_not_zero(leads: Any, tmp_path: Path) -> None:
    def http_get(
        url: str, params: dict[str, str] | None = None, headers: dict[str, str] | None = None
    ):
        raise requests.ConnectionError("simulated network failure")

    result = leads.lookup_leads(http_get, "rs111")
    assert result.europepmc == []
    assert result.gwas == []
    assert len(result.errors) == 2
    status = leads.lead_status_for(
        n_pubmed=0,
        n_europepmc=len(result.europepmc),
        n_gwas=len(result.gwas),
        errors=result.errors,
    )
    assert status == leads.LEAD_FAIL
    assert status != leads.LEAD_NONE


def test_run_second_pass_updates_index_and_keeps_strand(leads: Any, tmp_path: Path) -> None:
    out_dir = tmp_path / "packets"
    out_dir.mkdir()
    panel = pl.DataFrame(
        {
            "chrom": ["1", "2"],
            "pos": ["1", "2"],
            "ref": ["G", "A"],
            "alt": ["A", "T"],
            "rsid": ["rs111", "rs222"],
            "gene_symbol": ["GENEA", "GENEB"],
        }
    )
    # Monkeypatch expected N for this unit test via writing only what run uses;
    # call helpers directly with a 2-row index instead of main().
    index = pl.DataFrame(
        {
            "rsid": ["rs111", "rs222"],
            "n_candidate_papers": [1, 0],
            "pmids": ["101", ""],
            "status": ["has_candidates", "no_candidates_found"],
            "strand_flag": ["", "needs_human_strand_check"],
        }
    )
    for rsid in ("rs111", "rs222"):
        (out_dir / f"{rsid}.md").write_text(f"# packet {rsid}\n", encoding="utf-8")

    epmc_payload = {
        "resultList": {
            "result": [
                {
                    "pmid": "201",
                    "pmcid": "PMC9",
                    "title": "rs111 in abstract path",
                    "abstractText": "Body",
                    "pubYear": "2018",
                    "journalTitle": "J",
                }
            ]
        }
    }
    gwas_payload = {"_embedded": {"associations": []}}

    def http_get(
        url: str, params: dict[str, str] | None = None, headers: dict[str, str] | None = None
    ):
        response = MagicMock()
        response.status_code = 200
        response.raise_for_status = MagicMock()
        if "europepmc" in url and "fullTextXML" not in url:
            response.json.return_value = (
                epmc_payload
                if (params or {}).get("query", "").startswith("rs111")
                else {"resultList": {"result": []}}
            )
            return response
        if "fullTextXML" in url:
            response.text = "<article></article>"
            return response
        response.json.return_value = gwas_payload
        return response

    # Temporarily relax EXPECTED_N by patching module constants used in helpers.
    original_n = leads.EXPECTED_N
    leads.EXPECTED_N = 2
    try:
        index_path, counts, zero_all = leads.run_second_pass(
            panel=panel, index=index, out_dir=out_dir, http_get=http_get
        )
        frame = pl.read_csv(index_path)
        assert frame.height == 2
        assert "n_europepmc_leads" in frame.columns
        assert "n_gwas_catalog_leads" in frame.columns
        assert "lead_status" in frame.columns
        row222 = frame.filter(pl.col("rsid") == "rs222").to_dicts()[0]
        assert row222["strand_flag"] == "needs_human_strand_check"
        assert counts[leads.LEAD_HAS] + counts[leads.LEAD_NONE] + counts[leads.LEAD_FAIL] == 2
        assert isinstance(zero_all, int)
        text111 = (out_dir / "rs111.md").read_text(encoding="utf-8")
        assert "Secondary leads" in text111
        assert leads.GWAS_SECONDARY_LABEL.split(",")[0] in text111 or "secondary source" in text111
    finally:
        leads.EXPECTED_N = original_n


def test_zero_leads_all_three_count(leads: Any, tmp_path: Path) -> None:
    path = tmp_path / "index.csv"
    path.write_text(
        "rsid,n_candidate_papers,pmids,status,strand_flag,n_europepmc_leads,n_gwas_catalog_leads,lead_status\n"
        "rs1,0,,no_candidates_found,,0,0,no_leads_found\n"
        "rs2,1,1,has_candidates,,0,0,has_leads\n"
        "rs3,0,,no_candidates_found,,2,0,has_leads\n",
        encoding="utf-8",
    )
    original_n = leads.EXPECTED_N
    leads.EXPECTED_N = 3
    try:
        # zero_leads_all_three_count does not assert EXPECTED_N
        assert leads.zero_leads_all_three_count(path) == 1
    finally:
        leads.EXPECTED_N = original_n
