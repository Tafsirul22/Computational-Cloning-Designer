"""The last rung: proposing a vector rather than fitting the insert to one.

The point of these tests is that a proposed vector is only worth anything if
it would actually work: the parts must be real sequences from a citable
plasmid, the two cloning enzymes must cut the finished circle exactly once
each, and the start codon must land where a ribosome can use it.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq

from ccd.denovo import (SD_SPACING_MAX, SD_SPACING_MIN, build_mcs, compose,
                        harvest, propose, rbs_to_atg)

DONOR = (Path(__file__).resolve().parents[1] / "marker" / "fixtures"
         / "Addgene_42634_DEPOSITOR_FULL.gb")
STOP_FREE = [c for c in (a + b + d for a in "ACGT" for b in "ACGT"
                         for d in "ACGT") if c not in ("TAA", "TAG", "TGA")]


def _parts():
    return harvest(SeqIO.read(str(DONOR), "genbank"), source="donor")


def _insert(n_codons: int = 300, seed: int = 11) -> str:
    import random
    rnd = random.Random(seed)
    return ("ATG" + "".join(rnd.choice(STOP_FREE) for _ in range(n_codons))
            + "TAA")


# ------------------------------------------------------------- harvesting

def test_every_role_a_plasmid_needs_is_found_in_a_real_donor():
    parts = _parts()
    for role in ("origin", "marker", "promoter", "rbs", "terminator"):
        assert parts.get(role), role
        assert parts[role][0].sequence
        assert set(parts[role][0].sequence) <= set("ACGTN")


def test_harvested_parts_are_real_subsequences_of_the_donor():
    """Nothing is written from memory -- each part must be findable in the
    donor, or the proposal is an invention."""
    donor = str(SeqIO.read(str(DONOR), "genbank").seq).upper()
    for role, ps in _parts().items():
        assert ps[0].sequence in donor, role


def test_the_lacI_promoter_is_not_mistaken_for_the_cassette_promoter():
    """Both are annotated `promoter`; using lacI's would leave the insert
    untranscribed."""
    parts = _parts()
    assert "t7" in parts["promoter"][0].label.lower()
    assert "laci" in parts["repressor_promoter"][0].label.lower()


# -------------------------------------------------------------- composing

def test_a_proposed_vector_is_cut_exactly_once_by_each_enzyme():
    prop, why = compose(_parts(), "BamHI", "HindIII", insert=_insert())
    assert prop is not None, why
    for name in (prop.upstream, prop.downstream):
        assert len(getattr(R, name).search(Seq(prop.sequence),
                                           linear=False)) == 1


def test_an_enzyme_that_cuts_the_insert_is_refused():
    ins = _insert()
    # plant a BamHI site in the insert
    ins = ins[:300] + "GGATCC" + ins[306:]
    prop, why = compose(_parts(), "BamHI", "HindIII", insert=ins)
    assert prop is None
    assert "cuts the insert" in why[0]


def test_a_missing_part_is_reported_not_invented():
    parts = _parts()
    del parts["origin"]
    prop, why = compose(parts, "BamHI", "HindIII")
    assert prop is None
    assert "origin" in why[0]


def test_the_start_codon_lands_where_a_ribosome_can_use_it():
    prop, why = compose(_parts(), "BamHI", "HindIII", insert=_insert())
    assert prop is not None, why
    assert SD_SPACING_MIN <= prop.spacing <= SD_SPACING_MAX


def test_spacing_is_computed_from_the_enzyme_not_assumed():
    """The cut sits fst5 bases into the site, so the pad has to account for
    each enzyme separately."""
    assert rbs_to_atg("BamHI", 7) == 7 + (R.BamHI.fst5 or 0)
    assert rbs_to_atg("NotI", 7) == 7 + (R.NotI.fst5 or 0)


def test_the_polylinker_carries_both_sites_in_order():
    mcs = build_mcs("BamHI", "HindIII")
    assert str(R.BamHI.site) in mcs
    assert str(R.HindIII.site) in mcs
    assert mcs.index(str(R.BamHI.site)) < mcs.index(str(R.HindIII.site))


# --------------------------------------------------------------- proposals

def test_proposals_prefer_enzymes_a_lab_can_actually_buy():
    """Alphabetical order offers AbsI, which almost nobody stocks."""
    props, _ = propose(_parts(), _insert(), limit=3)
    assert props
    for name in (props[0].upstream, props[0].downstream):
        assert len(getattr(R, name).supplier_list()) >= 5


def test_a_proposal_exists_for_the_insert_no_backbone_could_take():
    core = _insert(1200, seed=5)
    props, why = propose(_parts(), core, limit=2)
    assert props, why
    for p in props:
        for name in (p.upstream, p.downstream):
            assert not getattr(R, name).search(Seq(core), linear=True)


def test_the_proposed_vector_accepts_the_insert_in_frame():
    """The whole point: cut the proposal, ligate the insert, and the protein
    the construct encodes must be the one the insert encodes."""
    core = _insert(400, seed=3)
    prop, why = compose(_parts(), "BamHI", "HindIII", insert=core)
    assert prop is not None, why
    vec = prop.sequence
    up_cut = R.BamHI.search(Seq(vec), linear=False)[0]
    dn_cut = R.HindIII.search(Seq(vec), linear=False)[0]
    assert up_cut < dn_cut
    construct = vec[:up_cut - 1] + core + vec[dn_cut - 1:]
    assert core in construct
    tail = construct[construct.index(core):]
    tail = tail[:len(tail) // 3 * 3]
    assert str(Seq(core).translate()) in str(Seq(tail).translate())


@pytest.mark.parametrize("pair", [("BamHI", "HindIII"), ("BamHI", "NotI"),
                                  ("BamHI", "SpeI")])
def test_several_pairs_give_usable_backbones(pair):
    prop, why = compose(_parts(), pair[0], pair[1], insert=_insert())
    assert prop is not None, why
    assert prop.size > 2000
    assert SD_SPACING_MIN <= prop.spacing <= SD_SPACING_MAX
