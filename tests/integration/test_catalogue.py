"""The backbone catalogue.

One hard-coded vector means one set of sites. The catalogue makes backbone
choice a search, which is what "it cannot find a suitable insertion area"
really needs. The tests below mostly guard against the catalogue being
confidently wrong, which is worse than being empty.
"""

from __future__ import annotations

from pathlib import Path

from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq

from ccd.catalogue import (CatalogueEntry, index_file, load, save, select)

FIX = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
DONOR = FIX / "Addgene_42634_DEPOSITOR_FULL.gb"
STOP_FREE = [c for c in (a + b + d for a in "ACGT" for b in "ACGT"
                         for d in "ACGT") if c not in ("TAA", "TAG", "TGA")]


def _entry() -> CatalogueEntry:
    return index_file(DONOR, reference="Addgene #42634", name="pET28a")


def _insert(n: int = 400, seed: int = 11) -> str:
    import random
    rnd = random.Random(seed)
    return "ATG" + "".join(rnd.choice(STOP_FREE) for _ in range(n)) + "TAA"


def test_properties_are_computed_from_the_sequence_not_declared():
    e = _entry()
    assert e.size == len(SeqIO.read(str(DONOR), "genbank").seq)
    assert e.is_expression_vector
    assert {"origin", "marker", "promoter", "rbs", "terminator"} <= set(e.roles)


def test_a_unique_cutter_is_not_treated_as_a_usable_one():
    """AsiSI cuts this plasmid exactly once -- inside KanR. Opening there
    costs the resistance marker, so no colony survives. The catalogue must
    separate the two ideas."""
    e = _entry()
    assert "AsiSI" in e.unique_cutters
    assert "AsiSI" not in e.openable
    assert len(e.openable) < len(e.unique_cutters)


def test_every_openable_enzyme_cuts_inside_the_cassette():
    e = _entry()
    seq = str(SeqIO.read(str(DONOR), "genbank").seq).upper()
    assert e.window
    for name in e.openable:
        pos = getattr(R, name).search(Seq(seq), linear=False)
        assert len(pos) == 1, name
        assert e.window[0] <= pos[0] <= e.window[1], name


def test_the_openable_set_is_the_vectors_real_polylinker():
    """A check against the published map rather than against our own code."""
    e = _entry()
    for expected in ("XbaI", "XhoI", "NotI", "PstI", "SphI", "BglII"):
        assert expected in e.openable, expected


def test_selection_only_offers_pairs_that_spare_the_insert():
    e = _entry()
    ins = _insert()
    for m in select([e], ins):
        for a, b in m.usable_pairs:
            assert not getattr(R, a).search(Seq(ins), linear=True)
            assert not getattr(R, b).search(Seq(ins), linear=True)


def test_selection_offers_only_directional_pairs():
    """Two enzymes leaving the same overhang let the insert go in backwards."""
    e = _entry()
    for m in select([e], _insert()):
        for a, b in m.usable_pairs:
            assert str(getattr(R, a).ovhgseq)
            assert str(getattr(R, b).ovhgseq)
            assert str(getattr(R, a).ovhgseq) != str(getattr(R, b).ovhgseq)


def test_an_insert_riddled_with_sites_gets_fewer_pairs_not_wrong_ones():
    e = _entry()
    plain = _insert(400, seed=2)
    loaded = plain
    for site in ("TCTAGA", "CTCGAG", "GCGGCCGC", "CTGCAG"):
        loaded = loaded[:120] + site + loaded[120 + len(site):]
    n_plain = len(select([e], plain)[0].usable_pairs) if select([e], plain) else 0
    got = select([e], loaded)
    n_loaded = len(got[0].usable_pairs) if got else 0
    assert n_loaded < n_plain
    for a, b in (got[0].usable_pairs if got else ()):
        assert not getattr(R, a).search(Seq(loaded), linear=True)


def test_a_non_expression_backbone_is_filtered_out_when_expression_is_needed():
    e = _entry()
    bare = CatalogueEntry(name="cloning-only", path="x", size=3000,
                          circular=True, roles=("origin", "marker"),
                          unique_cutters=e.unique_cutters,
                          openable=e.openable, window=e.window)
    assert not bare.is_expression_vector
    assert select([bare], _insert(), need_expression=True) == []
    assert select([bare], _insert(), need_expression=False)


def test_the_catalogue_survives_a_round_trip(tmp_path):
    e = _entry()
    p = tmp_path / "cat.json"
    save([e], p)
    back = load(p)[0]
    assert back.name == e.name
    assert back.openable == e.openable
    assert back.window == e.window
    assert back.size == e.size
