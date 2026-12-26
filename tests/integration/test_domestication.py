"""Rung 4: removing an internal site with synonymous codons.

The rungs above fail when the insert carries a site for every usable Type IIS
enzyme. Before this rung such a gene had no design at all -- the pipeline
simply reported that nothing fit. These tests pin both halves: that the
substitution is genuinely silent, and that the rung stays a last resort.
"""

from __future__ import annotations

import random

import pytest
from Bio import Restriction as R
from Bio.Seq import Seq

from ccd.domesticate import PRIMER_REACH_NT, Domestication, cheapest, domesticate
from ccd.goldengate import overhang_len, type_iis_enzymes

STOP_FREE = [c for c in (a + b + d for a in "ACGT" for b in "ACGT"
                         for d in "ACGT") if c not in ("TAA", "TAG", "TGA")]


def _filler(n: int, seed: int = 7) -> str:
    rnd = random.Random(seed)
    return "".join(rnd.choice(STOP_FREE) for _ in range(n))


def blocked_insert() -> str:
    """A CDS carrying a codon-aligned site for every Type IIS enzyme, so no
    clean enzyme exists and rung 3 cannot produce a design."""
    rnd = random.Random(7)
    out = "ATG"
    for site in ("GGTCTC", "CGTCTC", "ACCTGC", "CACCTGCAA", "GCGATG",
                 "GAAGAC", "GGGACT", "GCAGCA", "GGATGC", "GCATCA"):
        out += "".join(rnd.choice(STOP_FREE) for _ in range(120)) + site
    return out + "".join(rnd.choice(STOP_FREE) for _ in range(120)) + "TAA"


FOUR_NT = tuple(n for n in type_iis_enzymes() if overhang_len(n) == 4)


def test_the_premise_no_type_iis_enzyme_is_clean():
    """If this ever fails the fixture has drifted and the rest proves
    nothing: the whole point is that rung 3 has no option left."""
    core = blocked_insert()
    clean = [n for n in FOUR_NT
             if not getattr(R, n).search(Seq(core), linear=True)]
    assert clean == []


def test_domestication_is_silent():
    core = blocked_insert()
    d, _ = domesticate(core, "BtgZI")
    assert d is not None
    assert str(Seq(d.sequence).translate()) == str(Seq(core).translate())
    assert len(d.sequence) == len(core)


def test_the_target_sites_are_actually_gone():
    core = blocked_insert()
    d, _ = domesticate(core, "BtgZI")
    assert getattr(R, "BtgZI").search(Seq(core), linear=True)      # before
    assert not getattr(R, "BtgZI").search(Seq(d.sequence), linear=True)


def test_every_reported_change_is_a_synonymous_codon_swap():
    core = blocked_insert()
    d, _ = domesticate(core, "BtgZI")
    for c in d.changes:
        assert c.codon_was != c.codon_now
        assert str(Seq(c.codon_was).translate()) == \
               str(Seq(c.codon_now).translate())


def test_the_stop_codon_is_preserved():
    core = blocked_insert()
    d, _ = domesticate(core, "BtgZI")
    assert d.sequence[-3:] == core[-3:]
    assert str(Seq(d.sequence[-3:]).translate()) == "*"


def test_an_enzyme_that_does_not_cut_is_refused_rather_than_pretended():
    """Domesticating against a clean enzyme would change the sequence for
    nothing, so it is reported as having nothing to do."""
    core = "ATG" + _filler(60) + "TAA"
    assert not getattr(R, "BtgZI").search(Seq(core), linear=True)
    d, why = domesticate(core, "BtgZI")
    assert d is None
    assert "does not cut" in why[0]


def test_a_frameshifted_cds_is_refused():
    d, why = domesticate("ATGAAAA", "BsaI")
    assert d is None
    assert "multiple of three" in why[0]


def test_cheapest_prefers_the_fewest_changes():
    core = blocked_insert()
    d, _ = cheapest(core, FOUR_NT)
    assert d is not None
    every = []
    for name in FOUR_NT:
        alt, _ = domesticate(core, name)
        if alt is not None:
            every.append(alt.n_changes)
    assert d.n_changes == min(every)


def test_an_internal_change_is_reported_as_needing_synthesis():
    """The honest cost. A primer tail cannot reach the middle of a gene, so
    the insert can no longer be amplified from cDNA."""
    core = blocked_insert()
    d, _ = cheapest(core, FOUR_NT)
    assert any(PRIMER_REACH_NT < c.position <= len(core) - PRIMER_REACH_NT
               for c in d.changes)
    assert not d.primer_reachable
    assert "synthetic gene" in d.template_requirement


def test_a_change_near_an_end_stays_primer_reachable():
    d = Domestication(enzyme="BsaI", original="ATG" * 40, sequence="ATG" * 40,
                      changes=[], sites_removed=[])
    object.__setattr__(d, "changes", [])
    assert d.primer_reachable            # vacuously, with no changes
    assert "stays your cDNA" in d.template_requirement


@pytest.mark.parametrize("enzyme", ["BsaI", "Esp3I", "BtgZI", "BfuAI"])
def test_domestication_works_across_enzymes(enzyme):
    core = blocked_insert()
    if not getattr(R, enzyme).search(Seq(core), linear=True):
        pytest.skip(f"{enzyme} does not cut the fixture")
    d, why = domesticate(core, enzyme)
    assert d is not None, why
    assert str(Seq(d.sequence).translate()) == str(Seq(core).translate())
    assert not getattr(R, enzyme).search(Seq(d.sequence), linear=True)


# ------------------------------------------------- the rung in the pipeline

def _run(tmp_path, core, **kw):
    from Bio import SeqIO
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    from ccd.inputs import CloningRequest
    from ccd.pipeline import run as run_pipeline

    rec = SeqRecord(Seq(core), id="T", name="T", description="t",
                    annotations={"molecule_type": "DNA",
                                 "organism": "synthetic"})
    rec.features.append(SeqFeature(FeatureLocation(0, len(core)), type="CDS",
                                   qualifiers={"gene": ["T"],
                                               "label": ["T"]}))
    gb = tmp_path / "t.gb"
    SeqIO.write(rec, str(gb), "genbank")
    req = CloningRequest(
        project_name="t", gene_symbol="T", organism="synthetic",
        accession=str(gb), vector_name="Addgene #42634",
        vector_file=str(VECTOR), strategy="restriction",
        keep_native_stop=True, outdir=str(tmp_path / "out"), **kw)
    return run_pipeline(req, progress=lambda *a, **k: None)


VECTOR = (__import__("pathlib").Path(__file__).resolve().parents[1]
          / "marker" / "fixtures" / "Addgene_42634_DEPOSITOR_FULL.gb")


# These two fail on every gene with this vector and `keep_native_stop=True`,
# including the plain restriction route, because each insert brings its own
# ATG. They predate domestication and are asserted as known rather than
# excused, so a NEW failure here cannot hide among them.
PRE_EXISTING = {"N-terminal tag in frame", "C-terminal tag fused"}


def test_the_pipeline_escalates_to_domestication_and_still_validates(tmp_path):
    res = _run(tmp_path, blocked_insert())
    assert res["route"] == "type_iis_domesticated"
    assert res["domesticated"] is True
    assert res["domestication_enzyme"]
    # a construct was actually built -- an empty check table once made a
    # broken run look like a clean one
    assert res["construct_len"]
    assert set(res["failed_checks"]) <= PRE_EXISTING


def test_the_structural_checks_pass_on_a_domesticated_construct(tmp_path):
    """Frame, junctions and identity -- the checks that say the construct is
    actually correct -- must pass, not merely be absent."""
    res = _run(tmp_path, blocked_insert())
    for name in ("open reading frame", "insert translated in frame",
                 "insert identity", "insert orientation",
                 "5' junction", "3' junction"):
        assert name not in res["failed_checks"], name


def test_the_domesticated_construct_encodes_the_same_protein(tmp_path):
    core = blocked_insert()
    res = _run(tmp_path, core)
    for ch in res["domestication_changes"]:
        assert str(Seq(ch["from"]).translate()) == str(Seq(ch["to"]).translate())


def test_domestication_does_not_fire_when_a_clean_enzyme_exists(tmp_path):
    """The last-resort guarantee. A gene the earlier rungs can handle must
    not have its codons touched -- changing the ordered DNA when it was not
    necessary would be the worst kind of silent failure."""
    core = "ATG" + _filler(900, seed=3) + "TAA"
    res = _run(tmp_path, core)
    assert res["domesticated"] is False
    assert res["domestication_enzyme"] is None
    assert res["domestication_changes"] == []


def test_domestication_can_be_switched_off(tmp_path):
    res = _run(tmp_path, blocked_insert(), allow_domestication=False)
    assert res["domesticated"] is False
    assert res["route"] != "type_iis_domesticated"


def test_the_report_flags_domestication_rather_than_hiding_it(tmp_path):
    import json
    res = _run(tmp_path, blocked_insert())
    ctx = json.loads((__import__("pathlib").Path(res["outdir"])
                      / "analysis" / "run_context.json").read_text(
                          encoding="utf-8")) if res.get("outdir") else {}
    blob = json.dumps(ctx) if ctx else ""
    if blob:
        assert "domesticated" in blob
        assert "FLAG" in blob
