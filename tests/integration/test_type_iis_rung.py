"""The Type IIS rung: ends are built by PCR instead of found in the insert.

The case these tests pin down is the one the conventional engine cannot
answer. A long coding sequence contains a site for nearly every 6-cutter, so
"no site inside the insert" eventually excludes everything. A Type IIS enzyme
cuts outside its recognition sequence, so the overhang is whatever the primer
tail says, and the recognition sequence leaves with the stuffer.
"""

from pathlib import Path

import pytest
from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq

from ccd.goldengate import (design_tails, is_type_iis, overhang_len,
                            spacer_len, type_iis_enzymes)

FIXTURES = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
VECTOR = FIXTURES / "Addgene_42634_DEPOSITOR_FULL.gb"
RBS = "AAGGAGATATACC"          # T7 gene 10 RBS, removed by an XbaI+XhoI digest


def _vector() -> str:
    return str(SeqIO.read(VECTOR, "genbank").seq).upper()


def _hard_insert() -> str:
    """A long ORF that carries sites for the usual cutters.

    Built from a repeated block containing TCTAGA (XbaI) and CTCGAG (XhoI) so
    that the conventional route is genuinely blocked, while deliberately
    containing no CGTCTC/GAGACG (Esp3I) and no GGTCTC/GAGACC (BsaI).
    """
    block = ("ATGGCAGAAGATCTAGAACCGATTAAAGCACTCGAGTTTGATAAACCGATGGCAGAA"
             "CATTGGAAACCGATTAAAGCAGAAGATTTTGATAAACCGATGGCAGAACATTGGAAA")
    core = block * 24                       # ~2.7 kb, a length that blocks 6-cutters
    core = core[:len(core) // 3 * 3]
    return core + "TAA"


def test_type_iis_detection_matches_the_cut_geometry():
    # cuts beyond its own recognition sequence
    assert is_type_iis("BsaI") and is_type_iis("Esp3I") and is_type_iis("SapI")
    # cuts inside it
    assert not is_type_iis("XbaI")
    assert not is_type_iis("EcoRI")
    assert not is_type_iis("NotI")
    # overhang widths the rung has to match against the vector digest
    assert overhang_len("BsaI") == 4
    assert overhang_len("Esp3I") == 4
    assert overhang_len("SapI") == 3
    assert overhang_len("XbaI") == 4
    assert overhang_len("NdeI") == 2


def test_only_five_prime_overhang_enzymes_are_offered():
    names = type_iis_enzymes()
    assert names, "no Type IIS enzyme available"
    for n in names:
        enz = getattr(R, n)
        assert enz.is_5overhang() and not enz.is_blunt()
        assert is_type_iis(n)


def test_the_conventional_route_is_genuinely_blocked_for_this_insert():
    core = _hard_insert()
    assert len(R.XbaI.search(Seq(core), linear=True)) > 0
    assert len(R.XhoI.search(Seq(core), linear=True)) > 0


def test_type_iis_tails_rescue_a_blocked_insert():
    core = _hard_insert()
    plan, reasons = design_tails(core, "XbaI", "XhoI", upstream_restore=RBS)
    assert plan is not None, reasons
    enz = getattr(R, plan.enzyme)
    # the chosen enzyme must be absent from the insert itself
    assert not enz.search(Seq(core), linear=True)
    # the tails introduce exactly two sites, and cutting releases one fragment
    assert len(enz.search(Seq(plan.amplicon), linear=True)) == 2
    # the released fragment presents the overhangs the vector digest leaves
    assert plan.insert_fragment.startswith(plan.upstream_overhang)
    assert plan.upstream_overhang == str(R.XbaI.ovhgseq)
    assert plan.downstream_overhang == str(R.XhoI.ovhgseq)
    # and it carries the rebuilt vector context plus the whole core
    assert RBS in plan.insert_fragment
    assert core in plan.insert_fragment


def test_the_ligated_construct_keeps_the_reading_frame():
    vec, core = _vector(), _hard_insert()
    plan, _ = design_tails(core, "XbaI", "XhoI", upstream_restore=RBS)
    xba = R.XbaI.search(Seq(vec), linear=False)[0]
    xho = R.XhoI.search(Seq(vec), linear=False)[0]
    final = vec[:xba - 1] + plan.insert_fragment + vec[xho - 1:]
    assert len(final) == (xba - 1) + len(plan.insert_fragment) + len(vec) - (xho - 1)
    # the rebuilt RBS sits immediately before the start codon, as in pET-28a
    i = final.find(RBS)
    assert i > 0
    assert final[i + len(RBS):i + len(RBS) + 3] == "ATG"
    # and the ORF runs the full length of the insert
    orf = final[i + len(RBS):]
    prot = str(Seq(orf[:len(orf) // 3 * 3]).translate())
    assert prot.index("*") == len(core) // 3 - 1


def test_overhang_width_must_match_the_vector_digest():
    core = _hard_insert()
    # NdeI leaves 2 nt; no 4-nt Type IIS enzyme can fill that end
    plan, reasons = design_tails(core, "NdeI", "XhoI")
    assert plan is None
    assert any("nt overhang" in r for r in reasons)


def test_three_prime_overhang_vectors_are_rejected():
    core = _hard_insert()
    # PstI leaves a 3' overhang, which cannot meet a Type IIS 5' overhang
    plan, reasons = design_tails(core, "PstI", "XhoI")
    assert plan is None
    assert any("3' overhang" in r for r in reasons)


def test_blunt_vector_ends_are_rejected_with_an_explanation():
    core = _hard_insert()
    plan, reasons = design_tails(core, "EcoRV", "XhoI")
    assert plan is None
    assert any("blunt" in r for r in reasons)


@pytest.mark.parametrize("up,down", [("XbaI", "XhoI"), ("EcoRI", "XhoI"),
                                     ("BamHI", "XhoI"), ("NotI", "XhoI")])
def test_the_rung_works_across_common_vector_pairs(up, down):
    core = _hard_insert()
    plan, reasons = design_tails(core, up, down)
    assert plan is not None, reasons
    assert plan.upstream_overhang == str(getattr(R, up).ovhgseq)
    assert plan.downstream_overhang == str(getattr(R, down).ovhgseq)
    assert plan.insert_fragment.startswith(plan.upstream_overhang)


def test_spacer_width_is_read_off_the_enzyme_not_assumed():
    """Assuming one spacer base puts the cut in the wrong place.

    BsaI is GGTCTCN^NNNN, but BfuAI is ACCTGCNNNN^NNNN and BtgZI is
    GCGATGNNNNNNNNNN^NNNN. A tail built with a single spacer base for those
    would cut four and ten bases short of the intended overhang.
    """
    assert spacer_len("BsaI") == 1
    assert spacer_len("Esp3I") == 1
    assert spacer_len("SapI") == 1
    assert spacer_len("BfuAI") == 4
    assert spacer_len("PaqCI") == 4
    assert spacer_len("BtgZI") == 10


@pytest.mark.parametrize("enzyme", ["BsaI", "Esp3I", "BfuAI", "PaqCI"])
def test_wide_spacer_enzymes_still_place_the_overhang_correctly(enzyme):
    core = _hard_insert()
    plan, reasons = design_tails(core, "XbaI", "XhoI", upstream_restore=RBS,
                                 shortlist=(enzyme,))
    assert plan is not None, reasons
    assert plan.enzyme == enzyme
    assert len(plan.spacer) == spacer_len(enzyme)
    # the cut must land exactly on the designed overhang
    assert plan.insert_fragment.startswith(plan.upstream_overhang)
    assert RBS in plan.insert_fragment
    assert core in plan.insert_fragment
