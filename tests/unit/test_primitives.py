"""Unit tests for the sequence primitives and the GenBank reader.

These guard the things that silently corrupt every downstream result:
reverse complement, translation, coordinate conversion, overlapping-match
search, and parity between the stdlib parser and Biopython.
"""

from __future__ import annotations

import pytest
from Bio import SeqIO
from Bio.Seq import Seq


# --------------------------------------------------------------------------
# reverse complement / translation
# --------------------------------------------------------------------------

@pytest.mark.parametrize("seq,expected", [
    ("ATGC", "GCAT"),
    ("AAAA", "TTTT"),
    ("", ""),
    ("TCTAGA", "TCTAGA"),          # palindromic recognition site
    ("CTCGAG", "CTCGAG"),
    ("GGATCC", "GGATCC"),
    ("ATGGCCGCGAATTATTCCAG", "CTGGAATAATTCGCGGCCAT"),
])
def test_revcomp(marker, seq, expected):
    assert marker.revcomp(seq) == expected


def test_revcomp_is_an_involution(marker):
    s = "ATGGCCGCGAATTATTCCAGTCACTCCAACTTTTTGGCTGG"
    assert marker.revcomp(marker.revcomp(s)) == s


def test_revcomp_agrees_with_biopython(marker):
    s = "ATGGCCGCGAATTATTCCAGNNNACGT"
    assert marker.revcomp(s) == str(Seq(s).reverse_complement())


def test_codon_table_is_complete(marker):
    assert len(marker.STANDARD_CODON_TABLE) == 64
    assert marker.STANDARD_CODON_TABLE["ATG"] == "M"
    assert all(marker.STANDARD_CODON_TABLE[c] == "*"
               for c in ("TAA", "TAG", "TGA"))


def test_translate_agrees_with_biopython(marker):
    s = "ATGGCCGCGAATTATTCCAGCACGTGA"
    assert marker.translate(s) == str(Seq(s).translate())


def test_translate_ignores_trailing_partial_codon(marker):
    assert marker.translate("ATGGCC") == "MA"
    assert marker.translate("ATGGCCA") == "MA"
    assert marker.translate("ATGGCCAT") == "MA"


@pytest.mark.parametrize("seq,expected", [
    ("GGCC", 100.0),
    ("ATAT", 0.0),
    ("ATGC", 50.0),
])
def test_gc_percent(marker, seq, expected):
    assert marker.gc_percent(seq) == pytest.approx(expected)


def test_gc_percent_empty_does_not_divide_by_zero(marker):
    assert marker.gc_percent("") == 0.0


# --------------------------------------------------------------------------
# overlapping-match search
# --------------------------------------------------------------------------

def test_find_all_is_one_based(marker):
    assert marker.find_all("ATG", "ATG") == [1]
    assert marker.find_all("ATG", "CATG") == [2]


def test_find_all_catches_overlapping_matches(marker):
    # A naive str.find loop with start=pos+len would report only one.
    assert marker.find_all("AAA", "AAAAA") == [1, 2, 3]


def test_find_all_returns_empty_when_absent(marker):
    assert marker.find_all("TCTAGA", "GGGGGG") == []


# --------------------------------------------------------------------------
# GenBank reader
# --------------------------------------------------------------------------

def test_parses_locus_and_topology(marker, fixtures_dir):
    rec = marker.parse_genbank(
        (fixtures_dir / "OL989372_pET28a_derivative.gb").read_text())
    assert rec.length == 6835
    assert rec.topology == "circular"
    assert rec.version == "OL989372.1"


def test_multiline_translation_qualifier_is_joined(marker, fixtures_dir):
    """Regression: the first version captured only the first wrapped line,
    reporting a 400 aa protein as 44 aa."""
    rec = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    cds = next(f for f in rec.features if f["type"] == "CDS")
    assert len(cds["qualifiers"]["translation"]) == 400
    assert " " not in cds["qualifiers"]["translation"]


def test_multiline_note_qualifier_keeps_word_spacing(marker, fixtures_dir):
    rec = marker.parse_genbank(
        (fixtures_dir / "OL989372_pET28a_derivative.gb").read_text())
    notes = [f["qualifiers"]["note"] for f in rec.features
             if "note" in f["qualifiers"]]
    joined = " ".join(notes)
    assert "replication" in joined
    assert "originof" not in joined.replace(" ", "x")  # no lost space


def test_sequence_matches_declared_length(marker, fixtures_dir):
    for name in ("NM_024334.gb", "NM_000207.gb",
                 "OL989372_pET28a_derivative.gb", "L09137.gb"):
        rec = marker.parse_genbank((fixtures_dir / name).read_text())
        assert len(rec.sequence) == rec.length, name
        assert set(rec.sequence) <= set("ACGTN"), name


@pytest.mark.parametrize("name", [
    "NM_024334.gb", "NM_002046.gb", "NM_000546.gb",
    "NM_000207.gb", "NM_021064.gb", "L09137.gb",
    "OL989372_pET28a_derivative.gb",
])
def test_parser_parity_with_biopython(marker, fixtures_dir, name):
    """The stdlib reader exists so CI can run before Biopython installs.
    It must agree with Biopython on sequence and length, or it is a liability."""
    path = fixtures_dir / name
    mine = marker.parse_genbank(path.read_text())
    theirs = SeqIO.read(path, "genbank")
    assert mine.sequence == str(theirs.seq).upper()
    assert mine.length == len(theirs.seq)


def test_checksum_is_stable_and_sequence_dependent(marker, fixtures_dir):
    a = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    b = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    c = marker.parse_genbank((fixtures_dir / "NM_000207.gb").read_text())
    assert a.checksum == b.checksum
    assert a.checksum != c.checksum
    assert a.checksum.startswith("sha256:")


# --------------------------------------------------------------------------
# coordinate conversion
# --------------------------------------------------------------------------

@pytest.mark.parametrize("loc,expected", [
    ("143..1345", (143, 1345)),
    ("complement(560..1375)", (560, 1375)),
    ("1..6835", (1, 6835)),
    ("no numbers here", None),
])
def test_simple_span(marker, loc, expected):
    assert marker.simple_span(loc) == expected


def test_cds_slice_uses_one_based_inclusive_coordinates(marker, fixtures_dir):
    """143..1345 must yield 1203 bp, not 1202 or 1204."""
    rec = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    start, end = 143, 1345
    cds = rec.sequence[start - 1:end]
    assert len(cds) == 1203
    assert cds[:3] == "ATG"
    assert cds[-3:] == "TGA"
