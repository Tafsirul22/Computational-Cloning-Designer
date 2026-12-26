"""Recovering a coding sequence from a file that carries no annotation.

A FASTA holds the sequence and nothing else: no CDS, no exons, no features
at all. Pointed at one, the designer used to stop with "has no annotated CDS;
supply --cds start..end" -- a command-line flag quoted in a desktop dialog
box, with no coordinates, for a record whose accession was sitting in the
header the whole time.

The accession is enough to fetch the annotation, so the tool does that. What
it must never do is accept annotation from a record whose sequence differs:
one indel between versions shifts every downstream coordinate and truncates
the protein without anything looking wrong.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from ccd import retrieve


def _bare(seq: str, ident: str = "NM_000492.4") -> SeqRecord:
    r = SeqRecord(Seq(seq), id=ident, name=ident)
    r.features = []
    return r


def _annotated(seq: str, a: int, b: int,
               ident: str = "NM_000492.4") -> SeqRecord:
    r = SeqRecord(Seq(seq), id=ident, name=ident)
    r.features = [SeqFeature(SimpleLocation(a - 1, b), type="CDS")]
    return r


# ------------------------------------------------------------- longest ORF

def test_the_longest_orf_is_found_in_any_frame():
    # ATG at 1-based 3, TAA ending at 14
    assert retrieve.longest_orf("AAATGAAACCCTAAGG") == (3, 14)


def test_the_longest_orf_wins_not_the_first():
    short = "ATGAAATAA"                       # 9 bp, frame 0
    spacer = "CC"                             # pushes the next into frame 2
    long_ = "ATG" + "AAA" * 8 + "TGA"         # 30 bp
    span = retrieve.longest_orf(short + spacer + long_)
    assert span is not None
    assert span[1] - span[0] + 1 == len(long_)


def test_a_sequence_with_no_complete_orf_gives_nothing():
    assert retrieve.longest_orf("AAACCCGGGTTT") is None


def test_rna_is_handled_as_dna():
    """Transcript records are sometimes served with U rather than T."""
    assert retrieve.longest_orf("AAAUGAAACCCUAAGG") == (3, 14)


# -------------------------------------------------------------- recovery

def test_an_already_annotated_record_is_left_alone(tmp_path, monkeypatch):
    def explode(*a, **k):                      # must not be called
        raise AssertionError("no fetch should happen")
    monkeypatch.setattr(retrieve, "fetch_genbank", explode)
    rec = _annotated("ATG" + "AAA" * 5 + "TAA", 1, 21)
    out, note = retrieve.annotate_if_bare(rec, tmp_path)
    assert out is rec
    assert note == ""


def test_annotation_is_taken_from_the_matching_genbank_record(tmp_path,
                                                              monkeypatch):
    seq = "ATG" + "AAA" * 10 + "TAA"
    written = _annotated(seq, 1, len(seq))

    def fake_fetch(accession, cache_dir, api_key=""):
        path = Path(cache_dir) / f"{accession}.gb"
        path.parent.mkdir(parents=True, exist_ok=True)
        written.annotations["molecule_type"] = "DNA"
        from Bio import SeqIO
        SeqIO.write(written, str(path), "genbank")
        return path, None

    monkeypatch.setattr(retrieve, "fetch_genbank", fake_fetch)
    out, note = retrieve.annotate_if_bare(_bare(seq), tmp_path)
    assert any(f.type == "CDS" for f in out.features)
    assert "identical" in note


def test_annotation_is_refused_when_the_sequence_differs(tmp_path,
                                                         monkeypatch):
    """The guard that matters. A later version of the same accession can
    differ by an indel; reusing its coordinates would silently shift the
    frame."""
    mine = "ATG" + "AAA" * 10 + "TAA"
    theirs = "ATG" + "AAA" * 11 + "TAA"        # one codon longer
    other = _annotated(theirs, 1, len(theirs))

    def fake_fetch(accession, cache_dir, api_key=""):
        path = Path(cache_dir) / f"{accession}.gb"
        path.parent.mkdir(parents=True, exist_ok=True)
        other.annotations["molecule_type"] = "DNA"
        from Bio import SeqIO
        SeqIO.write(other, str(path), "genbank")
        return path, None

    monkeypatch.setattr(retrieve, "fetch_genbank", fake_fetch)
    out, note = retrieve.annotate_if_bare(_bare(mine), tmp_path)
    assert not any(f.type == "CDS" for f in out.features), "must not adopt it"
    assert "not identical" in note


def test_a_non_accession_header_is_reported_not_fetched(tmp_path,
                                                        monkeypatch):
    monkeypatch.setattr(retrieve, "fetch_genbank",
                        lambda *a, **k: pytest.fail("should not fetch"))
    out, note = retrieve.annotate_if_bare(
        _bare("ATGAAATAA", ident="my_construct_v3"), tmp_path)
    assert not out.features
    assert "not an NCBI accession" in note


def test_a_failed_fetch_is_a_note_not_an_exception(tmp_path, monkeypatch):
    """Offline, the run must still reach a message the user can act on."""
    def boom(*a, **k):
        raise OSError("getaddrinfo failed")
    monkeypatch.setattr(retrieve, "fetch_genbank", boom)
    out, note = retrieve.annotate_if_bare(_bare("ATGAAATAA"), tmp_path)
    assert "could not fetch" in note


# --------------------------------------------------------- error message

def test_the_error_names_the_gui_field_and_gives_coordinates():
    from ccd.pipeline import _no_cds_message
    seq = "CC" + "ATG" + "AAA" * 20 + "TAA" + "GG"
    msg = _no_cds_message(_bare(seq), "could not fetch NM_1.1 (offline)")
    assert "CDS span" in msg, "the desktop field must be named"
    assert "--cds" in msg, "the command-line flag too"
    assert "3..68" in msg, f"must give the coordinates to paste: {msg}"
    assert "could not fetch" in msg, "say what recovery was tried"
    assert "occasionally is not" in msg, "must not oversell the guess"


def test_the_error_explains_what_a_fasta_lacks():
    from ccd.pipeline import _no_cds_message
    msg = _no_cds_message(_bare("ATG" + "AAA" * 5 + "TAA"))
    assert "FASTA" in msg
    assert "GenBank" in msg


# ------------------------------------------------------------- end to end

@pytest.mark.skipif(not os.environ.get("CCD_LIVE_NCBI"),
                    reason="set CCD_LIVE_NCBI=1 to query NCBI for real")
def test_the_reported_failure_against_the_real_record(tmp_path):
    """The bug as reported: a CFTR transcript with no annotation on it.

    Built by stripping the features off the real NM_000492.4, which is
    exactly what downloading it as FASTA does, then recovering them.
    """
    path, _ = retrieve.fetch_genbank("NM_000492.4", tmp_path)
    from Bio import SeqIO
    full = SeqIO.read(str(path), "genbank")
    bare = _bare(str(full.seq), ident="NM_000492.4")
    assert not bare.features, "the premise: a bare record"

    out, note = retrieve.annotate_if_bare(bare, tmp_path)
    cds = next((f for f in out.features if f.type == "CDS"), None)
    assert cds is not None, note
    assert "identical" in note
    # CFTR is 1,480 residues; the recovered span must encode exactly that
    coding = str(out.seq)[int(cds.location.start):int(cds.location.end)]
    assert len(coding) == 4443, len(coding)
    protein = str(Seq(coding).translate()).rstrip("*")
    assert len(protein) == 1480
    assert "*" not in protein, "a misplaced span shows up as internal stops"
