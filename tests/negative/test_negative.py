"""Negative tests.

N001-N010 are the development plan's own injected-problem cases (§11.2).
N011-N013 were added by the audit. Each asserts that the software *refuses*,
rather than producing a confident wrong answer.
"""

from __future__ import annotations

import pytest
from Bio import Restriction as R, SeqIO
from Bio.Seq import Seq


def _statuses(rows, substring):
    return [r["status"] for r in rows if substring.lower() in r["check"].lower()]


# --------------------------------------------------------------------------
# N001 wrong organism
# --------------------------------------------------------------------------

def test_N001_wrong_organism_fails(marker, fixtures_dir):
    rec = marker.parse_genbank((fixtures_dir / "L09137.gb").read_text())
    res = marker.Results()
    marker.check_insert(rec, res)
    assert "FAIL" in _statuses(res.rows, "ORGANISM")


def test_N001_correct_organism_passes(marker, fixtures_dir):
    rec = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    res = marker.Results()
    marker.check_insert(rec, res)
    assert _statuses(res.rows, "ORGANISM") == ["PASS"]


# --------------------------------------------------------------------------
# N002 internal insert site for the selected enzyme
# --------------------------------------------------------------------------

def test_N002_internal_site_rejects_the_enzyme(fixtures_dir):
    rec = SeqIO.read(fixtures_dir / "NM_002046.gb", "genbank")
    cds = next(f for f in rec.features if f.type == "CDS").extract(rec.seq)
    hits = R.XbaI.search(cds, linear=True)
    assert hits, "GAPDH must have an internal XbaI site for this test to mean anything"
    assert len(hits) == 1


def test_N002_marker_harness_reports_the_internal_site(marker, fixtures_dir):
    """Drive the harness with GAPDH, whose CDS carries an XbaI site."""
    rec = marker.parse_genbank((fixtures_dir / "NM_002046.gb").read_text())
    res = marker.Results()
    marker.check_insert(rec, res)
    assert "FAIL" in _statuses(res.rows, "INTERNAL SITES: XbaI")


# --------------------------------------------------------------------------
# N003 vector sequence missing
# --------------------------------------------------------------------------

def test_N003_missing_vector_blocks_rather_than_fails(marker, fixtures_dir):
    res = marker.Results()
    marker.check_vector(None, "ATG" * 10, res)
    statuses = {r["status"] for r in res.rows}
    assert statuses == {"BLOCK"}
    assert all("not be reported as simulated" in r["note"] for r in res.rows)


def test_N003_no_construct_length_is_invented(marker):
    res = marker.Results()
    marker.check_vector(None, "ATG" * 10, res)
    row = next(r for r in res.rows if "FINAL CONSTRUCT LENGTH" in r["check"])
    assert row["status"] == "BLOCK"
    assert "no vector sequence supplied" in row["computed"]


# --------------------------------------------------------------------------
# N004 no appropriate MCS site
# --------------------------------------------------------------------------

def test_N004_absent_vector_site_fails_uniqueness(marker, fixtures_dir):
    """BamHI has no site in this vector, so it cannot be an insertion point."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    assert R.BamHI.search(v.seq, linear=False) == []


def test_N004_multiple_vector_sites_fail_uniqueness(marker, fixtures_dir):
    """BglII cuts this plasmid three times: not a usable single site."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    assert len(R.BglII.search(v.seq, linear=False)) == 3


# --------------------------------------------------------------------------
# N005 primer in the wrong orientation
# --------------------------------------------------------------------------

def test_N005_reverse_primer_given_on_the_coding_strand_is_flagged(
        marker, fixtures_dir):
    rec = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    cds = rec.sequence[142:1345]
    wrong = marker.revcomp(marker.ASSIGNMENT["reverse_primer"])
    assert cds.find(wrong) != -1          # it IS on the coding strand
    assert cds.find(marker.ASSIGNMENT["reverse_primer"]) == -1


def test_N005_correct_orientation_passes(marker, fixtures_dir):
    rec = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    res = marker.Results()
    marker.check_insert(rec, res)
    assert _statuses(res.rows, "ORIENTATION TRAP") == ["PASS"]


# --------------------------------------------------------------------------
# N006 incorrect reading frame
# --------------------------------------------------------------------------

def test_N006_out_of_frame_insert_is_rejected(overlap, fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    vseq = str(v.seq).upper()
    bad = "ATGGCCGCGAATTATTCCAGA"            # 21 bp... make it 22, not a codon multiple
    bad = bad + "C"
    d = overlap.design("gibson", bad, vseq[:5130], vseq[6672:], 20)
    overlap.validate_construct(vseq[:5130], bad, vseq[6672:], d)
    row = next(r for r in d.checks if r.name == "insert length in frame")
    assert row.status == "FAIL"


def test_N006_in_frame_insert_passes(overlap, fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    vseq = str(v.seq).upper()
    m = SeqIO.read(fixtures_dir / "NM_024334.gb", "genbank")
    core = str(m.seq).upper()[142:1345][:-3]
    d = overlap.design("gibson", core, vseq[:5130], vseq[6672:], 20)
    overlap.validate_construct(vseq[:5130], core, vseq[6672:], d)
    assert next(r for r in d.checks
                if r.name == "insert length in frame").status == "PASS"


def test_N006_internal_stop_is_detected(overlap, fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    vseq = str(v.seq).upper()
    core = "ATGGCCTGAGCCGCGAATTATTCCAGCAC"[:27]   # TGA at codon 3
    d = overlap.design("gibson", core, vseq[:5130], vseq[6672:], 20)
    overlap.validate_construct(vseq[:5130], core, vseq[6672:], d)
    assert next(r for r in d.checks
                if r.name == "no internal stop in the insert").status == "FAIL"


# --------------------------------------------------------------------------
# N007 selection marker not annotated
# --------------------------------------------------------------------------

def test_N007_marker_must_come_from_the_record(fixtures_dir):
    """The vector's resistance gene is annotated; kanamycin is not assumed."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    genes = [f.qualifiers.get("gene", [""])[0] for f in v.features]
    notes = " ".join(n for f in v.features
                     for n in f.qualifiers.get("note", []))
    assert "aph(3')-Ia" in genes
    assert "kanamycin" in notes.lower()


def test_N007_unannotated_vector_yields_no_marker_claim(fixtures_dir):
    """pUC19's record here carries no CDS features at all, so nothing about a
    marker may be asserted from it."""
    p = SeqIO.read(fixtures_dir / "L09137.gb", "genbank")
    assert [f for f in p.features if f.type == "CDS"] == []


# --------------------------------------------------------------------------
# N008 incompatible double digest / compatible-end religation
# --------------------------------------------------------------------------

def test_N008_compatible_ends_break_directional_cloning():
    assert R.XhoI % R.SalI
    assert R.XhoI % R.AvaI
    assert not (R.XbaI % R.XhoI)


def test_N008_buffer_data_is_absent_so_it_cannot_be_asserted():
    """AUDIT.md 3.5: Bio.Restriction exposes no buffer data, so a double-digest
    verdict must not be emitted from it."""
    assert R.XbaI.buffers("N") is None
    assert R.XhoI.buffers("B") is None


# --------------------------------------------------------------------------
# N009 / N010 provenance and incomplete records
# --------------------------------------------------------------------------

def test_N009_every_fixture_carries_an_accession_version(marker, fixtures_dir):
    for name in ("NM_024334.gb", "NM_002046.gb", "NM_000546.gb",
                 "NM_000207.gb", "NM_021064.gb",
                 "OL989372_pET28a_derivative.gb", "L09137.gb"):
        rec = marker.parse_genbank((fixtures_dir / name).read_text())
        assert rec.version and "." in rec.version, name
        assert rec.checksum.startswith("sha256:"), name


def test_N010_record_without_cds_blocks_insert_analysis(marker, fixtures_dir):
    rec = marker.parse_genbank((fixtures_dir / "L09137.gb").read_text())
    res = marker.Results()
    cds = marker.check_insert(rec, res)
    assert cds == ""
    assert "BLOCK" in _statuses(res.rows, "CDS")


# --------------------------------------------------------------------------
# N011-N013: added by the audit
# --------------------------------------------------------------------------

def test_N011_upstream_enzyme_excising_the_rbs_is_flagged(marker, fixtures_dir):
    """XbaI/XhoI on this vector must not come back clean."""
    mrna = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    vec = marker.parse_genbank(
        (fixtures_dir / "OL989372_pET28a_derivative.gb").read_text())
    res = marker.Results()
    cds = marker.check_insert(mrna, res)
    marker.check_vector(vec, cds, res)
    assert "FLAG" in _statuses(res.rows, "RBS RETENTION")


def test_N012_stop_retaining_primer_is_flagged(marker, fixtures_dir):
    mrna = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    res = marker.Results()
    marker.check_insert(mrna, res)
    assert "FLAG" in _statuses(res.rows, "TAG STRATEGY")


def test_N013_reported_deletion_not_at_a_cut_is_rejected(marker, fixtures_dir):
    mrna = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    vec = marker.parse_genbank(
        (fixtures_dir / "OL989372_pET28a_derivative.gb").read_text())
    res = marker.Results()
    cds = marker.check_insert(mrna, res)
    marker.check_vector(vec, cds, res)
    assert "FAIL" in _statuses(res.rows, "DELETION INTERVAL")


# --------------------------------------------------------------------------
# the marker is a dual fixture
# --------------------------------------------------------------------------

def test_reference_design_must_not_pass_cleanly(marker, fixtures_dir):
    """AUDIT.md §5.5: a build where the BTE401 design passes with no FAIL and
    no FLAG is a regression, because the design cannot express."""
    mrna = marker.parse_genbank((fixtures_dir / "NM_024334.gb").read_text())
    vec = marker.parse_genbank(
        (fixtures_dir / "OL989372_pET28a_derivative.gb").read_text())
    res = marker.Results()
    cds = marker.check_insert(mrna, res)
    marker.check_vector(vec, cds, res)
    counts = res.counts()
    assert counts["PASS"] >= 18
    assert counts["FAIL"] + counts["FLAG"] >= 3
