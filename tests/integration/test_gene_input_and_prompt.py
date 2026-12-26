"""Gene-name input and the per-run agent prompt.

Two separate promises. First, that a gene symbol and a species are enough --
and that what comes back is a curated, spliced transcript, because genomic
DNA carries introns a bacterial host cannot remove. Second, that the prompt
handed to an AI agent describes the run truthfully, failures included: an
agent told the design is validated will write that it is.

The network is kept out of the suite. Resolution is exercised against
recorded responses, and the one live test is skipped unless CCD_LIVE_NCBI is
set, so a failing suite always means failing code rather than a failing
connection.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from ccd import agent_prompt
from ccd.retrieve import GeneHit


# ------------------------------------------------------------- resolution

def test_curated_transcripts_are_recognised():
    assert GeneHit("NM_002135.5", "nuclear receptor", 2635).is_curated
    assert not GeneHit("XM_005268824.4", "PREDICTED: ...", 2557).is_curated


def test_curated_records_outrank_predicted_ones(monkeypatch):
    """NR4A1 came back as a PREDICTED XM_ transcript because its one NM_
    record fell outside the result window. Sorting after the fact cannot
    recover what the search never returned, so the curated query is asked
    first -- this pins that it is asked at all."""
    from ccd import retrieve
    asked: list[str] = []

    def fake_get(url: str) -> str:
        asked.append(url)
        if "esearch" in url:
            if "srcdb_refseq_known" in url:
                return "<eSearchResult><IdList><Id>1</Id></IdList>" \
                       "</eSearchResult>"
            return "<eSearchResult><IdList><Id>9</Id></IdList></eSearchResult>"
        return ('<eSummaryResult><DocSum>'
                '<Item Name="AccessionVersion">NM_002135.5</Item>'
                '<Item Name="Title">Homo sapiens NR4A1, mRNA</Item>'
                '<Item Name="Length">2635</Item></DocSum></eSummaryResult>')

    monkeypatch.setattr(retrieve, "_get", fake_get)
    hits, term = retrieve.find_mrna("NR4A1", "Homo sapiens")
    assert "srcdb_refseq_known" in asked[0], "curated query must come first"
    assert hits[0].accession == "NM_002135.5"
    assert hits[0].is_curated


def test_the_broader_query_is_only_used_as_a_fallback(monkeypatch):
    from ccd import retrieve
    asked: list[str] = []

    def fake_get(url: str) -> str:
        asked.append(url)
        if "esearch" in url:
            if "srcdb_refseq_known" in url:
                return "<eSearchResult><IdList/></eSearchResult>"
            return "<eSearchResult><IdList><Id>9</Id></IdList></eSearchResult>"
        return ('<eSummaryResult><DocSum>'
                '<Item Name="AccessionVersion">XM_1.1</Item>'
                '<Item Name="Title">PREDICTED</Item>'
                '<Item Name="Length">900</Item></DocSum></eSummaryResult>')

    monkeypatch.setattr(retrieve, "_get", fake_get)
    hits, term = retrieve.find_mrna("SOMETHING", "Homo sapiens")
    assert len(asked) >= 2
    assert hits and not hits[0].is_curated


def test_a_gene_with_no_mrna_record_says_what_to_do(monkeypatch, tmp_path):
    """Prokaryotes are annotated on the genome. Returning a 4.6 Mb genome
    would be worse than stopping, so the error has to be actionable."""
    from ccd import retrieve
    monkeypatch.setattr(retrieve, "_get",
                        lambda url: "<eSearchResult><IdList/></eSearchResult>")
    with pytest.raises(LookupError) as err:
        retrieve.fetch_mrna_by_gene("lacZ", "Escherichia coli", tmp_path)
    msg = str(err.value)
    assert "Prokaryotes" in msg
    assert "needs no splicing" in msg


@pytest.mark.skipif(not os.environ.get("CCD_LIVE_NCBI"),
                    reason="set CCD_LIVE_NCBI=1 to query NCBI for real")
def test_live_resolution_of_known_genes():
    from ccd.retrieve import find_mrna
    for symbol, expected in (("REN", "NM_000537"), ("CFTR", "NM_000492"),
                             ("NR4A1", "NM_002135")):
        hits, _ = find_mrna(symbol, "Homo sapiens")
        assert hits[0].accession.startswith(expected)


# ----------------------------------------------------------- agent prompt

def _ctx(**over) -> dict:
    base = {
        "request": {"gene_symbol": "NR4A1", "organism": "Homo sapiens",
                    "vector_name": "pET-28a(+)"},
        "resolved_accession": "NM_002135.5",
        "route": "restriction",
        "chosen_pair": "XbaI + NotI",
        "construct_len": 7041,
        "blocking": [],
        "tables": {
            "final_primers": [{"name": "F1", "full_sequence": "ACGACTTCTAGA",
                               "total_length": 12, "tm": 59.2, "gc": 55.6}],
            "construct_checks": [
                {"check": "open reading frame", "result": "PASS",
                 "detail": "ok"},
                {"check": "N-terminal tag in frame", "result": "FAIL",
                 "detail": "no 6xHis"},
            ],
        },
    }
    base.update(over)
    return base


def test_the_prompt_reports_failed_checks_rather_than_burying_them():
    text = agent_prompt.build(_ctx(), Path("."))
    assert "FAILED  N-terminal tag in frame" in text
    assert "do not describe the design as fully validated" in text


def test_a_clean_run_is_not_made_to_look_broken():
    ctx = _ctx()
    ctx["tables"]["construct_checks"] = [
        {"check": "open reading frame", "result": "PASS", "detail": "ok"}]
    text = agent_prompt.build(ctx, Path("."))
    assert "Every structural check passed" in text
    assert "FAILED" not in text


def test_primer_sequences_are_carried_in_full():
    """The one thing a language model must never regenerate from memory."""
    text = agent_prompt.build(_ctx(), Path("."))
    assert "ACGACTTCTAGA" in text
    assert "never retype them" in text


def test_each_route_is_explained_in_its_own_terms():
    for route, needle in (("type_iis", "separate"),
                          ("type_iis_domesticated", "not the wild-type"),
                          ("de_novo_vector", "DOES NOT EXIST")):
        text = agent_prompt.build(_ctx(route=route), Path("."))
        assert needle in text, route


def test_domestication_and_proposal_costs_are_stated():
    text = agent_prompt.build(_ctx(
        route="type_iis_domesticated", domesticated=True,
        domestication_enzyme="BtgZI",
        domestication_changes=[{"codon": 437, "from": "GAT", "to": "GAC"}],
        domestication_needs_synthesis=True), Path("."))
    assert "BtgZI" in text
    assert "must be synthesised rather than amplified from cDNA" in text


def test_the_prompt_lists_the_files_the_run_actually_wrote(tmp_path):
    for sub, name in (("sequences", "insert.fasta"), ("figures", "fig.png"),
                      ("tables", "pairs.csv")):
        (tmp_path / sub).mkdir(parents=True, exist_ok=True)
        (tmp_path / sub / name).write_text("x", encoding="utf-8")
    text = agent_prompt.build(_ctx(), tmp_path)
    for name in ("insert.fasta", "fig.png", "pairs.csv"):
        assert name in text
    assert "describing them from memory" in text


def test_the_prompt_is_written_beside_the_report(tmp_path):
    path = agent_prompt.write(_ctx(), tmp_path)
    assert path.exists()
    assert path.parent.name == "report"
    assert "PROMPT FOR AN AI AGENT" in path.read_text(encoding="utf-8")
