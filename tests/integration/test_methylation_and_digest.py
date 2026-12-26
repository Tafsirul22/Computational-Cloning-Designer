"""Methylation blocking and virtual digests.

Both are checks the course's own tool chain performs -- NEBcutter shows
methylation states, Restriction Analyzer shows the fragments a digest
produces -- and the engine previously did neither. `methylation_sensitive`
was recorded on every enzyme and then never consulted.
"""

from __future__ import annotations

from pathlib import Path

from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq

from ccd.digest import (MIN_VISIBLE_BP, choose_diagnostic, fragments,
                        gel_rows, visible_bands)
from ccd.methylation import blocked_in, check_site, site_span

FIXTURES = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
DEPOSIT = FIXTURES / "Addgene_42634_DEPOSITOR_FULL.gb"


def _vector() -> str:
    return str(SeqIO.read(str(DEPOSIT), "genbank").seq).upper()


def _first(seq: str, name: str) -> int:
    return getattr(R, name).search(Seq(seq), linear=True)[0]


# --------------------------------------------------------------- methylation

def test_xbai_blocking_depends_on_the_following_bases():
    """The textbook case. TCTAGA carries no GATC, but TCTAGATC does, so
    whether XbaI cuts depends on context rather than on the enzyme."""
    blocked = "GGGGTCTAGATCGGGG"
    clear = "GGGGTCTAGAAATGGG"
    h1 = check_site(blocked, "XbaI", _first(blocked, "XbaI"), circular=False)
    h2 = check_site(clear, "XbaI", _first(clear, "XbaI"), circular=False)
    assert h1.dam and h1.blocked
    assert not h2.dam and not h2.blocked


def test_clai_blocking_depends_on_the_preceding_base():
    """ATCGAT is Dam-blocked when preceded by G, giving GATCGAT."""
    blocked = "CCCCGATCGATCCCCC"
    clear = "CCCCTATCGATACCCC"
    assert check_site(blocked, "ClaI", _first(blocked, "ClaI"),
                      circular=False).blocked
    assert not check_site(clear, "ClaI", _first(clear, "ClaI"),
                          circular=False).blocked


def test_an_enzyme_whose_own_site_contains_gatc_is_always_blocked():
    """BclI is TGATCA; the motif is inside the site, so no context saves it."""
    seq = "GGGGTGATCAGGGGG"
    assert check_site(seq, "BclI", _first(seq, "BclI"), circular=False).blocked


def test_a_motif_in_context_does_not_flag_an_insensitive_enzyme():
    """StuI sits next to CCWGG but is not methylation-sensitive, so warning
    about it would be noise. The catalogue's own verdict gates the report."""
    seq = "GGGCCAGGCCTGGCC"
    h = check_site(seq, "StuI", _first(seq, "StuI"), circular=False)
    assert h.dcm and not h.biopython_methylable and not h.blocked


def test_the_deposit_pairs_in_use_are_not_methylation_blocked():
    vec = _vector()
    assert blocked_in(vec, "XbaI", "XhoI") == []
    assert blocked_in(vec, "XbaI", "NotI") == []


def test_mboi_is_blocked_everywhere_on_the_deposit():
    """MboI recognises GATC itself, so every one of its sites is blocked --
    a sanity check that the scan is not silently returning nothing."""
    hits = blocked_in(_vector(), "MboI", "MboI")
    assert len(hits) > 10
    assert all(h.dam for h in hits)
    assert all("dam-/dcm-" in h.advice() for h in hits)


def test_site_span_follows_the_biopython_cut_convention():
    seq = _vector()
    pos = getattr(R, "XbaI").search(Seq(seq), linear=False)[0]
    start, end = site_span("XbaI", pos)
    assert end - start + 1 == 6
    assert seq[start - 1:end] == "TCTAGA"


# -------------------------------------------------------------------- digest

def test_fragment_lengths_always_sum_to_the_molecule():
    """The invariant that catches off-by-one errors in circular wrap-around."""
    vec = _vector()
    for names in (("XbaI",), ("XbaI", "XhoI"), ("EcoRV",), ("PstI", "NotI")):
        assert sum(fragments(vec, *names)) == len(vec), names


def test_a_single_cutter_linearises_a_circular_plasmid():
    vec = _vector()
    assert fragments(vec, "XhoI") == [len(vec)]


def test_a_linear_molecule_gives_one_more_fragment_than_cuts():
    seq = "AAAA" + "TCTAGA" + "TTTT" + "CTCGAG" + "GGGG"
    assert len(fragments(seq, "XbaI", "XhoI", circular=False)) == 3
    assert sum(fragments(seq, "XbaI", "XhoI", circular=False)) == len(seq)


def test_the_deposit_excision_matches_the_verified_figure():
    """XbaI + XhoI removes 446 bp, as established for the NR4A1 design."""
    assert 446 in fragments(_vector(), "XbaI", "XhoI")


def test_co_migrating_and_invisible_fragments_are_not_counted_as_bands():
    # 4,000 and 3,800 differ by 5%, so they run as one band
    assert visible_bands([4000, 3800]) == [4000]
    # 4,000 and 2,000 differ by 50%, so they resolve
    assert visible_bands([4000, 2000]) == [4000, 2000]
    # anything under the dye front is gone
    assert visible_bands([4000, MIN_VISIBLE_BP - 1]) == [4000]


def test_a_diagnostic_digest_actually_distinguishes_the_clone():
    vec = _vector()
    # a construct that differs from the parent by a large insert
    construct = vec[:5029] + "CTAGA" + "ATG" + "GCA" * 500 + "TAA" + vec[5474:]
    best = choose_diagnostic(construct, vec, limit=3)
    assert best
    for d in best:
        assert d.distinguishes
        assert d.construct_bands != d.parent_bands
        assert d.score > 0
        assert all(b >= MIN_VISIBLE_BP for b in d.construct_bands)


def test_gel_rows_mark_what_will_not_be_seen():
    rows = gel_rows([5000, 50])
    assert rows[0]["visible"] == "yes"
    assert rows[1]["visible"].startswith("no")
