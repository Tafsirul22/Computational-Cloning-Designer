"""Integration tests for the overlap-based primer designer.

Runs four inserts of different length and composition into the same pET-28a
junction, plus the engine-specific rules for Gibson, In-Fusion, LIC and USER.
"""

from __future__ import annotations

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

# Junction used throughout: insert after vector base 5130 (...GGCAGCCAT),
# vector resumes at 6673 (CTCGAG...), so the old insert is excised.
INSERTION_POINT = 5130
RESUME_AT = 6673

INSERTS = {
    "NM_024334": ("TMEM43", 143, 1345),
    "NM_000546": ("TP53", 143, 1324),
    "NM_000207": ("INS", 60, 392),
    "NM_021064": ("H2AC11", 30, 422),
}


@pytest.fixture(scope="module")
def vector(fixtures_dir):
    v = SeqIO.read(fixtures_dir / "OL989372_pET28a_derivative.gb", "genbank")
    return str(v.seq).upper()


def _core(fixtures_dir, acc, keep_stop=False):
    _, start, end = INSERTS[acc]
    m = SeqIO.read(fixtures_dir / f"{acc}.gb", "genbank")
    cds = str(m.seq).upper()[start - 1:end]
    return cds if keep_stop else cds[:-3]


def _design(overlap, vector, core, engine="gibson", homology=20):
    up, down = vector[:INSERTION_POINT], vector[RESUME_AT - 1:]
    d = overlap.design(engine, core, up, down, homology)
    overlap.validate_construct(up, core, down, d)
    return d


def _status(d, name):
    return next(r.status for r in d.checks if r.name == name)


def _fails(d):
    return [r.name for r in d.checks if r.status == "FAIL"]


# --------------------------------------------------------------------------
# every insert, Gibson at a 20 nt arm
# --------------------------------------------------------------------------

@pytest.mark.parametrize("acc", list(INSERTS))
def test_gibson_design_has_no_failures(overlap, vector, fixtures_dir, acc):
    d = _design(overlap, vector, _core(fixtures_dir, acc))
    assert _fails(d) == [], f"{acc}: {_fails(d)}"


@pytest.mark.parametrize("acc", list(INSERTS))
def test_primer_tails_carry_vector_homology_not_enzyme_sites(
        overlap, vector, fixtures_dir, acc):
    d = _design(overlap, vector, _core(fixtures_dir, acc))
    assert d.forward.upper().startswith(d.up_arm)
    assert vector.find(d.up_arm) != -1
    for site in ("TCTAGA", "CTCGAG", "CATATG", "GGATCC"):
        assert site not in d.forward[:len(d.up_arm)].upper(), site


@pytest.mark.parametrize("acc", list(INSERTS))
def test_upstream_junction_reads_in_frame(overlap, vector, fixtures_dir, acc):
    d = _design(overlap, vector, _core(fixtures_dir, acc))
    assert _status(d, "upstream junction reads in frame") == "PASS"


@pytest.mark.parametrize("acc", list(INSERTS))
def test_stop_removal_keeps_the_c_terminal_tag_in_frame(
        overlap, vector, fixtures_dir, acc):
    core = _core(fixtures_dir, acc)
    assert len(core) % 3 == 0
    fused = core[-9:] + vector[RESUME_AT - 1:RESUME_AT + 17]
    assert "*" not in str(Seq(fused).translate())
    assert str(Seq(fused).translate()).endswith("HHHH")


@pytest.mark.parametrize("acc", list(INSERTS))
def test_keeping_the_stop_blocks_the_c_terminal_tag(
        overlap, vector, fixtures_dir, acc):
    """AUDIT.md G-02, generalised: a retained stop truncates before the tag."""
    core = _core(fixtures_dir, acc, keep_stop=True)
    fused = core[-9:] + vector[RESUME_AT - 1:RESUME_AT + 17]
    assert "*" in str(Seq(fused).translate())


# --------------------------------------------------------------------------
# reconstructed protein for the marker case
# --------------------------------------------------------------------------

def test_tmem43_fusion_protein_is_correct(overlap, vector, fixtures_dir):
    core = _core(fixtures_dir, "NM_024334")
    construct = vector[:INSERTION_POINT] + core + vector[RESUME_AT - 1:]
    orf = construct[5070:5070 + 63 + len(core) + 27]
    pep = str(Seq(orf[:len(orf) // 3 * 3]).translate())
    assert pep.startswith("MGSSHHHHHHSSGLVPRGSH")   # N-terminal tag retained
    assert "MAANYSSTST" in pep                       # TMEM43 begins in frame
    assert "LEHHHHHH" in pep                         # C-terminal tag fused
    assert pep.index("MAANYSSTST") < pep.index("LEHHHHHH")


def test_construct_length_is_computed_not_asserted(overlap, vector,
                                                   fixtures_dir):
    core = _core(fixtures_dir, "NM_024334")
    construct = vector[:INSERTION_POINT] + core + vector[RESUME_AT - 1:]
    excised = RESUME_AT - INSERTION_POINT - 1
    assert len(construct) == len(vector) - excised + len(core)
    assert excised == 1542
    assert len(construct) == 6835 - 1542 + 1200 == 6493


# --------------------------------------------------------------------------
# engine-specific rules
# --------------------------------------------------------------------------

def test_lic_is_rejected_on_this_vector(overlap, vector, fixtures_dir):
    """AUDIT.md 3.6: the dGTP chew-back needs a G-free tail, and the pET-28a
    leader is G-rich. The engine must refuse rather than emit dead primers."""
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                engine="lic", homology=14)
    fails = _fails(d)
    assert any("G-free run" in f for f in fails), fails


def test_lic_succeeds_on_a_g_free_junction(overlap, fixtures_dir):
    """Control: a purpose-built LIC vector has an engineered G-free stretch."""
    up = "ACCTAACTAACTAACTAACTAACT"          # G-free upstream arm
    down = "TAACTAACTAACTAACTAACTAAC"        # G-free downstream arm
    core = _core(fixtures_dir, "NM_024334")
    d = overlap.design("lic", core, up, down, 14)
    assert [r.name for r in d.checks
            if r.status == "FAIL" and "G-free" in r.name] == []


def test_user_engine_enforces_overhang_rules(overlap, vector, fixtures_dir):
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                engine="user", homology=9)
    assert _status(d, "upstream overhang length") == "PASS"
    assert _status(d, "upstream overhang not palindromic") == "PASS"


def test_infusion_uses_a_shorter_arm(overlap, vector, fixtures_dir):
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                engine="infusion", homology=15)
    assert len(d.up_arm) == 15 and len(d.down_arm) == 15
    assert _fails(d) == []


# --------------------------------------------------------------------------
# arm-length tuning (AUDIT.md 3.6, finding 1)
# --------------------------------------------------------------------------

@pytest.mark.parametrize("homology,expect_flag", [
    (18, False), (20, False), (22, True), (25, True),
])
def test_gc_rich_leader_requires_arm_tuning(overlap, vector, fixtures_dir,
                                            homology, expect_flag):
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                homology=homology)
    flagged = _status(d, "upstream arm Tm") == "FLAG"
    assert flagged is expect_flag, f"homology {homology}"


@pytest.mark.parametrize("engine,homology,expected", [
    ("gibson", 20, {"PASS", "FLAG"}),
    ("infusion", 15, {"PASS", "FLAG"}),
    ("lic", 14, {"INFO"}),
    ("user", 9, {"INFO"}),
])
def test_arm_tm_is_a_constraint_only_for_annealing_driven_engines(
        overlap, vector, fixtures_dir, engine, homology, expected):
    """Gibson and In-Fusion join by annealing the arms, so arm Tm matters.
    LIC and USER overhangs are made enzymatically and are short by design, so
    the same window must not be applied to them."""
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                engine=engine, homology=homology)
    assert _status(d, "upstream arm Tm") in expected


@pytest.mark.parametrize("engine,homology", [
    ("gibson", 20), ("infusion", 15), ("user", 9),
])
def test_every_engine_but_lic_is_viable_at_this_junction(
        overlap, vector, fixtures_dir, engine, homology):
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"),
                engine=engine, homology=homology)
    assert _fails(d) == [], f"{engine}: {_fails(d)}"


def test_no_restriction_site_is_required_in_the_amplicon(
        overlap, vector, fixtures_dir):
    d = _design(overlap, vector, _core(fixtures_dir, "NM_024334"))
    row = next(r for r in d.checks
               if r.name == "restriction site required in the amplicon")
    assert row.status == "PASS"
    assert "G-07 does not arise" in row.detail


# --------------------------------------------------------------------------
# synthesis practicality
# --------------------------------------------------------------------------

@pytest.mark.parametrize("acc", list(INSERTS))
def test_primers_are_orderable_length(overlap, vector, fixtures_dir, acc):
    d = _design(overlap, vector, _core(fixtures_dir, acc))
    assert len(d.forward) <= 60 and len(d.reverse) <= 60


def test_homology_arms_are_unique_in_the_final_construct(
        overlap, vector, fixtures_dir):
    """A repeated arm would allow misassembly."""
    core = _core(fixtures_dir, "NM_024334")
    construct = vector[:INSERTION_POINT] + core + vector[RESUME_AT - 1:]
    d = _design(overlap, vector, core)
    assert construct.count(d.up_arm) == 1
    assert construct.count(d.down_arm) == 1
