"""Mocked PubMed tests for allele-direction evidence packet builder."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any
from unittest.mock import MagicMock

import polars as pl
import pytest
import requests


def _load_packets() -> Any:
    path = Path("scripts/curation/build_allele_direction_packets.py")
    name = "build_allele_direction_packets"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def packets() -> Any:
    return _load_packets()


def _panel_frame() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["1", "2", "3"],
            "pos": ["1", "2", "3"],
            "ref": ["G", "A", "C"],
            "alt": ["A", "T", "G"],  # middle row is A/T palindrome
            "rsid": ["rs111", "rs222", "rs333"],
            "gene_symbol": ["GENEA", "GENEB", "GENEC"],
        }
    )


def test_needs_human_strand_check_palindrome_and_multi(packets: Any) -> None:
    assert packets.needs_human_strand_check("A", "T") is True
    assert packets.needs_human_strand_check("C", "G") is True
    assert packets.needs_human_strand_check("A", "G") is False
    assert packets.needs_human_strand_check("A", "C,G") is True
    assert packets.is_multi_allelic("C|T") is True


def test_parse_pubmed_xml_keeps_only_rsid_in_title_or_abstract(packets: Any) -> None:
    xml_text = """<?xml version="1.0"?>
    <PubmedArticleSet>
      <PubmedArticle>
        <MedlineCitation>
          <PMID>101</PMID>
          <Article>
            <ArticleTitle>Variant rs111 associates with longevity</ArticleTitle>
            <Abstract><AbstractText>Body without the id.</AbstractText></Abstract>
            <Journal><Title>Aging Cell</Title>
              <JournalIssue><PubDate><Year>2019</Year></PubDate></JournalIssue>
            </Journal>
          </Article>
        </MedlineCitation>
      </PubmedArticle>
      <PubmedArticle>
        <MedlineCitation>
          <PMID>102</PMID>
          <Article>
            <ArticleTitle>Unrelated title</ArticleTitle>
            <Abstract><AbstractText>Mentions rs999 only.</AbstractText></Abstract>
            <Journal><Title>Other</Title>
              <JournalIssue><PubDate><Year>2020</Year></PubDate></JournalIssue>
            </Journal>
          </Article>
        </MedlineCitation>
      </PubmedArticle>
      <PubmedArticle>
        <MedlineCitation>
          <PMID>103</PMID>
          <Article>
            <ArticleTitle>Title without id</ArticleTitle>
            <Abstract><AbstractText>Abstract mentions rs111 in a sentence. Next.</AbstractText></Abstract>
            <Journal><Title>J Gerontol</Title>
              <JournalIssue><PubDate><MedlineDate>2018 Spring</MedlineDate></PubDate></JournalIssue>
            </Journal>
          </Article>
        </MedlineCitation>
      </PubmedArticle>
    </PubmedArticleSet>
    """
    hits = packets.parse_pubmed_xml(xml_text, "rs111")
    assert [hit.pmid for hit in hits] == ["101", "103"]
    assert "rs111" in hits[0].sentence_with_rsid
    assert hits[0].year == "2019"
    assert hits[1].year == "2018"
    assert "rs111" in hits[1].sentence_with_rsid


def test_lookup_network_error_is_lookup_failed_not_no_candidates(
    packets: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(packets.time, "sleep", lambda _seconds: None)

    def boom(_url: str, _params: dict[str, str]) -> Any:
        raise requests.ConnectionError("simulated network down")

    status, hits, error = packets.lookup_variant(boom, rsid="rs111", gene="GENEA")
    assert status == packets.STATUS_FAIL
    assert hits == []
    assert error is not None
    assert "ConnectionError" in error


def test_run_packets_writes_index_and_status_counts(
    packets: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    panel = _panel_frame()

    def fake_lookup(
        _http_get: Any,
        *,
        rsid: str,
        gene: str,
    ) -> tuple[str, list[Any], str | None]:
        del gene
        if rsid == "rs111":
            return (
                packets.STATUS_HAS,
                [
                    packets.PaperHit(
                        pmid="101",
                        year="2019",
                        journal="Aging Cell",
                        title="Variant rs111 associates with longevity",
                        sentence_with_rsid="Variant rs111 associates with longevity",
                    )
                ],
                None,
            )
        if rsid == "rs222":
            return packets.STATUS_NONE, [], None
        return packets.STATUS_FAIL, [], "HTTPError: 500"

    monkeypatch.setattr(packets, "lookup_variant", fake_lookup)
    monkeypatch.setattr(packets, "EXPECTED_N", 3)

    index_path, counts = packets.run_packets(
        panel=panel,
        out_dir=tmp_path,
        http_get=lambda _u, _p: MagicMock(),
    )

    frame = pl.read_csv(index_path)
    assert frame.height == 3
    assert counts[packets.STATUS_HAS] == 1
    assert counts[packets.STATUS_NONE] == 1
    assert counts[packets.STATUS_FAIL] == 1
    strand = {
        str(row["rsid"]): str(row["strand_flag"] or "") for row in frame.iter_rows(named=True)
    }
    assert strand["rs222"] == packets.STRAND_FLAG  # A/T
    assert strand["rs111"] == ""
    assert (tmp_path / "rs111.md").is_file()
    assert (tmp_path / "rs222.md").is_file()
    assert (tmp_path / "rs333.md").is_file()


def test_rate_limited_session_waits(packets: Any) -> None:
    sleeps: list[float] = []
    clock = {"t": 0.0}

    def fake_sleep(seconds: float) -> None:
        sleeps.append(seconds)
        clock["t"] += seconds

    session = MagicMock()
    response = MagicMock()
    response.status_code = 200
    session.get.return_value = response
    client = packets.RateLimitedSession(
        min_interval_s=0.5,
        session=session,
        sleeper=fake_sleep,
        monotonic=lambda: clock["t"],
    )
    client.get("https://example.test", {"a": "1"})
    clock["t"] += 0.1
    client.get("https://example.test", {"a": "2"})
    assert sleeps
    assert sleeps[0] == pytest.approx(0.4, abs=1e-6)
    assert session.get.call_count == 2
