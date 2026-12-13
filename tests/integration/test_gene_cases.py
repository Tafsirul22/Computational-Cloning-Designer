"""Integration tests across five real RefSeq records and two plasmids.

Each gene is checked the way the marker harness checks TMEM43: the annotated
coordinates, the recomputed length, the translation against the record's own
/translation, and the restriction profile. Expected values live in
conftest.GENE_CASES and were read from the records, not from any document.
"""

from __future__ import annotations

import pytest
from Bio import Restriction as R, SeqIO
from Bio.Seq import Seq

ACCESSIONS = ["NM_024334", "NM_002046", "NM_000546", "NM_000207", "NM_021064"]


def _cds(fixtures_dir, acc):
    rec = SeqIO.read(fixtures_dir / f"{acc}.gb", "genbank")
    feat = next(f for f in rec.features if f.type == "CDS")
    return rec, feat, str(feat.extract(rec.seq)).upper()


# --------------------------------------------------------------------------
# CDS integrity, every gene
# --------------------------------------------------------------------------

@pytest.mark.parametrize("acc", ACCESSIONS)
def test_cds_coordinates_and_length(fixtures_dir, gene_cases, acc):
    gene, start, end, length, _, _ = gene_cases[acc]
    rec, feat, cds = _cds(fixtures_dir, acc)
    assert feat.qualifiers["gene"][0] == gene
    assert int(feat.location.start) + 1 == start
    assert int(feat.location.end) == end
    assert len(cds) == length
    assert end - start + 1 == length


@pytest.mark.parametrize("acc", ACCESSIONS)
def test_cds_is_a_whole_number_of_codons(fixtures_dir, acc):
    _, _, cds = _cds(fixtures_dir, acc)
    assert len(cds) % 3 == 0


@pytest.mark.parametrize("acc", ACCESSIONS)
def test_start_and_stop_codons(fixtures_dir, gene_cases, acc):
    *_, stop = gene_cases[acc]
    _, _, cds = _cds(fixtures_dir, acc)
    assert cds[:3] == "ATG"
    assert cds[-3:] == stop


@pytest.mark.parametrize("acc", ACCESSIONS)
def test_translation_matches_the_record(fixtures_dir, gene_cases, acc):
    *_, prot_len, _ = gene_cases[acc]
    _, feat, cds = _cds(fixtures_dir, acc)
    computed = str(Seq(cds).translate())
    assert computed.endswith("*")
    body = computed[:-1]
    assert len(body) == prot_len
    assert body == feat.qualifiers["translation"][0]


@pytest.mark.parametrize("acc", ACCESSIONS)
def test_no_internal_stop_codons(fixtures_dir, acc):
    _, _, cds = _cds(fixtures_dir, acc)
    assert "*" not in str(Seq(cds).translate())[:-1]


@pytest.mark.parametrize("acc", ACCESSIONS)
def test_marker_harness_agrees_on_every_gene(marker, fixtures_dir, acc):
    """The stdlib harness must reach the same numbers as Biopython."""
    rec = marker.parse_genbank((fixtures_dir / f"{acc}.gb").read_text())
    feat = next(f for f in rec.features if f["type"] == "CDS")
    start, end = marker.simple_span(feat["location"])
    cds = rec.sequence[start - 1:end]
    body = marker.translate(cds)[:-1]
    assert body == feat["qualifiers"]["translation"]


# --------------------------------------------------------------------------
# restriction profiles -- the enzyme-selection evidence
# --------------------------------------------------------------------------

def test_tmem43_is_clean_for_the_assignment_pair(fixtures_dir):
    _, _, cds = _cds(fixtures_dir, "NM_024334")
    assert R.XbaI.search(Seq(cds), linear=True) == []
    assert R.XhoI.search(Seq(cds), linear=True) == []


def test_gapdh_has_an_internal_xbai_site(fixtures_dir):
    """Positive control for rejection: GAPDH must NOT be clonable with XbaI."""
    _, _, cds = _cds(fixtures_dir, "NM_002046")
    assert R.XbaI.search(Seq(cds), linear=True) == [745]


def test_ndei_is_clean_in_every_test_insert(fixtures_dir):
    """NdeI is the recommended upstream replacement (AUDIT.md G-01)."""
    for acc in ACCESSIONS:
        _, _, cds = _cds(fixtures_dir, acc)
        assert R.NdeI.search(Seq(cds), linear=True) == [], acc


def test_ncoi_is_rejected_for_tmem43(fixtures_dir):
    """AUDIT.md G-04: the obvious alternative upstream enzyme cuts the insert."""
    _, _, cds = _cds(fixtures_dir, "NM_024334")
    assert R.NcoI.search(Seq(cds), linear=True) == [516]


@pytest.mark.parametrize("enzyme,expected_clean", [
    ("EcoRI", True), ("EcoRV", True), ("NotI", True),
    ("PstI", True), ("SfiI", True), ("XbaI", True),
    ("HindIII", False), ("NcoI", False), ("DpnI", False),
    ("Eco31I", False), ("SapI", False),
])
def test_addgene_open_enzyme_screen_against_tmem43(fixtures_dir, enzyme,
                                                   expected_clean):
    """AUDIT.md 3.7: which Addgene Open Enzyme endonucleases are usable here."""
    _, _, cds = _cds(fixtures_dir, "NM_024334")
    hits = getattr(R, enzyme).search(Seq(cds), linear=True)
    assert (hits == []) is expected_clean, f"{enzyme} -> {hits}"


def test_both_type_iis_options_cut_tmem43(fixtures_dir):
    """So Golden Gate is closed off for this insert via the Addgene set."""
    _, _, cds = _cds(fixtures_dir, "NM_024334")
    assert len(R.Eco31I.search(Seq(cds), linear=True)) == 2
    assert len(R.SapI.search(Seq(cds), linear=True)) == 1


# --------------------------------------------------------------------------
# vector-side
# --------------------------------------------------------------------------

def test_vector_sites_are_unique(fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    for enz in (R.XbaI, R.XhoI, R.NdeI):
        assert len(enz.search(v.seq, linear=False)) == 1, str(enz)


def test_xbai_sits_upstream_of_the_rbs(fixtures_dir):
    """AUDIT.md G-01, as an assertion: the XbaI cut precedes the Shine-Dalgarno
    motif, so an XbaI digest excises the ribosome binding site."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    seq = str(v.seq).upper()
    xbai = R.XbaI.search(v.seq, linear=False)[0]
    window = seq[xbai:xbai + 120]
    assert "AAGGAG" in window, "RBS not found downstream of the XbaI cut"
    assert window.index("AAGGAG") < 40


def test_ndei_sits_downstream_of_the_rbs(fixtures_dir):
    """The corrective design: NdeI leaves the RBS in the backbone."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    seq = str(v.seq).upper()
    ndei = R.NdeI.search(v.seq, linear=False)[0]
    assert "AAGGAG" in seq[:ndei][-120:]


def test_his_tag_and_thrombin_site_are_in_frame(fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    leader = str(v.seq).upper()[5070:5070 + 63]
    pep = str(Seq(leader).translate())
    assert pep.startswith("MGSSHHHHHH")
    assert "LVPRGS" in pep            # thrombin recognition site


def test_c_terminal_his_tag_follows_xhoi(fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    seq = str(v.seq).upper()
    start = seq.index("CTCGAG")          # 0-based start of the recognition site
    pep = str(Seq(seq[start:start + 27]).translate())
    assert pep == "LEHHHHHH*"


def test_biopython_search_returns_the_position_after_the_cut(fixtures_dir):
    """AUDIT.md G-06, as an assertion. Bio.Restriction.search() returns the
    1-based position of the first base AFTER the cut, not the site start.
    XhoI is C^TCGAG, so for a site starting at 1-based p it returns p + 1.
    Mixing the two conventions is an off-by-one in every fragment size."""
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    seq = str(v.seq).upper()
    site_start_1based = seq.index("CTCGAG") + 1
    assert R.XhoI.search(v.seq, linear=False)[0] == site_start_1based + 1
    # XbaI is T^CTAGA -- same one-base offset.
    xbai_start_1based = seq.index("TCTAGA") + 1
    assert R.XbaI.search(v.seq, linear=False)[0] == xbai_start_1based + 1
    # NdeI is CA^TATG -- the cut is two bases into the site.
    ndei_start_1based = seq.index("CATATG") + 1
    assert R.NdeI.search(v.seq, linear=False)[0] == ndei_start_1based + 2


def test_h2a_cds_length_matches_the_reported_deletion_interval(fixtures_dir):
    """AUDIT.md G-09: 5070-5462 is 393 bp. H2AC11's CDS is 393 bp -- which makes
    a core H2A type 1 variant a credible identity for the removed fragment.
    Length agreement is evidence, not proof; alignment is still required."""
    _, _, h2a = _cds(fixtures_dir, "NM_021064")
    assert len(h2a) == 5462 - 5070 + 1 == 393
    assert len(h2a) // 3 == 131          # 130 aa + stop


# --------------------------------------------------------------------------
# circular topology
# --------------------------------------------------------------------------

def test_puc19_is_circular_with_a_single_mcs_xbai_site(fixtures_dir):
    p = SeqIO.read(fixtures_dir / "L09137.gb", "genbank")
    assert p.annotations["topology"] == "circular"
    assert len(p.seq) == 2686
    assert len(R.XbaI.search(p.seq, linear=False)) == 1


def test_origin_spanning_site_needs_circular_search(fixtures_dir):
    """AUDIT.md G-05: a site split across position 1 is invisible to a linear
    search. This is why topology must be honoured."""
    s = Seq("A" + "GGGG" * 8 + "CTCGAG" + "CCCC" * 8 + "TCTAG")
    assert R.XbaI.search(s, linear=True) == []
    assert R.XbaI.search(s, linear=False) == [73]


def test_circular_and_linear_agree_when_no_site_spans_the_origin(fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    for enz in (R.XbaI, R.XhoI, R.NdeI):
        assert enz.search(v.seq, linear=True) == enz.search(v.seq, linear=False)


# --------------------------------------------------------------------------
# enzyme catalogue invariants
# --------------------------------------------------------------------------

def test_sticky_end_compatibility_enforces_directionality():
    """The pair chosen for directional cloning must have incompatible ends."""
    assert not (R.XbaI % R.XhoI)
    assert not (R.NdeI % R.XhoI)


def test_compatible_end_trap_is_detectable():
    """AUDIT.md 3.5: these all leave TCGA and would religate."""
    assert R.XhoI % R.SalI
    assert R.XhoI % R.AvaI


def test_overhang_geometry():
    assert R.XbaI.ovhgseq == "CTAG" and R.XbaI.is_5overhang()
    assert R.XhoI.ovhgseq == "TCGA" and R.XhoI.is_5overhang()
    assert R.PstI.ovhgseq == "TGCA" and not R.PstI.is_5overhang()
    assert R.HaeIII.is_blunt()


def test_sacii_offset_disagrees_with_the_reference_repo():
    """AUDIT.md 3.7: harshitmishra0310/restriction_site stores offset 2
    (CC^GCGG). REBASE gives offset 4 (CC_GC^GG)."""
    assert R.SacII.site == "CCGCGG"
    assert R.SacII.fst5 == 4
    assert R.SacII.elucidate() == "CC_GC^GG"
