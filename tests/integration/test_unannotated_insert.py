"""Regression tests for unannotated insert detection (Addgene #42634)."""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO

from ccd.inputs import CloningRequest
from ccd.pipeline import _cassette_window, _detect_unannotated_insert, _protected, run

FIXTURES = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
DEPOSIT = FIXTURES / "Addgene_42634_DEPOSITOR_FULL.gb"
NR4A1 = FIXTURES / "NM_002135.5.gb"


def test_unlabelled_rbs_and_unannotated_insert_detected():
    rec = SeqIO.read(str(DEPOSIT), "genbank")
    seq = str(rec.seq).upper()
    protected = _protected(rec)
    window = _cassette_window(rec)

    assert window is not None
    rbs_hits = [(s, e) for nm, s, e, cls in protected if nm.upper() == "RBS"]
    assert (5041, 5063) in rbs_hits, f"expected deposited RBS 5041..5063, got {rbs_hits}"

    auto_ins = _detect_unannotated_insert(seq, protected, window)
    assert auto_ins is not None
    _, s, e, cls = auto_ins
    assert cls == "insert"
    assert (s, e) == (5070, 5462)


def test_restriction_rejects_all_pairs_without_restoration(tmp_path):
    """Nothing can bracket this insert without taking the RBS with it.

    Every restriction pair on #42634 either leaves the old insert behind or
    excises vector context the cassette needs, so with restoration switched
    off the engine must come back empty rather than recommend one.
    """
    req = CloningRequest(
        project_name="nr4a1_deposit_rest",
        gene_symbol="NR4A1",
        organism="Homo sapiens",
        accession=str(NR4A1),
        vector_name="Addgene #42634 Pet28a_Synthetic_Human_H2A.1",
        vector_file=str(DEPOSIT),
        strategy="restriction",
        keep_native_stop=True,
        restore_removed_features=False,
        # Isolate the filter under test: rung 5 would propose a new backbone
        # and return a design, which is correct but is not what is being
        # asserted here.
        allow_denovo_vector=False,
        outdir=str(tmp_path),
    )
    res = run(req, progress=lambda *a, **k: None)
    assert res["chosen_pair"] is None
    assert res["chosen_passed"] is False


def test_restoring_the_rbs_makes_xbai_xhoi_buildable(tmp_path):
    """The standard workaround, done by the tool.

    XbaI + XhoI excises the RBS along with the old insert. Rebuilding that
    context on the forward tail makes the pair usable, and the construct must
    then match the overlap route base for base: 5,637 - 446 + 1,850 = 7,041.
    """
    req = CloningRequest(
        project_name="nr4a1_deposit_restore",
        gene_symbol="NR4A1",
        organism="Homo sapiens",
        accession=str(NR4A1),
        vector_name="Addgene #42634 Pet28a_Synthetic_Human_H2A.1",
        vector_file=str(DEPOSIT),
        strategy="restriction",
        forward_enzyme="XbaI",
        reverse_enzyme="XhoI",
        keep_native_stop=True,
        want_n_terminal_tag=False,
        want_c_terminal_tag=False,
        restore_removed_features=True,
        outdir=str(tmp_path),
    )
    res = run(req, progress=lambda *a, **k: None)

    assert res["chosen_pair"] == "XbaI + XhoI"
    assert res["chosen_passed"] is True
    assert res["blocking"] == []
    assert res["construct_len"] == 7041
    # The reading frame has to survive the rebuilt flanks, or the restoration
    # has only made the construct longer rather than correct.
    assert res["failed_checks"] == []

    rec = str(SeqIO.read(
        Path(res["outdir"]) / "sequences" / "recombinant_plasmid.fasta",
        "fasta").seq).upper()
    vec = str(SeqIO.read(str(DEPOSIT), "genbank").seq).upper()

    # The RBS the digest removed is back, and the old insert is not.
    assert "AAGGAGATATACC" in rec
    assert vec[5069:5462] not in rec


def test_restoration_respects_the_length_budget(tmp_path):
    """A tail nobody can order is not a design.

    With the budget set below the span that would have to be rebuilt, the
    pair must go back to being rejected instead of emitting a huge primer.
    """
    req = CloningRequest(
        project_name="nr4a1_deposit_budget",
        gene_symbol="NR4A1",
        organism="Homo sapiens",
        accession=str(NR4A1),
        vector_name="Addgene #42634 Pet28a_Synthetic_Human_H2A.1",
        vector_file=str(DEPOSIT),
        strategy="restriction",
        keep_native_stop=True,
        restore_removed_features=True,
        max_restore_nt=5,
        # As above: this test is about the budget rejecting a pair, not about
        # whether a different rung can rescue the run.
        allow_denovo_vector=False,
        outdir=str(tmp_path),
    )
    res = run(req, progress=lambda *a, **k: None)
    assert res["chosen_pair"] is None
    assert res["chosen_passed"] is False


def test_overlap_replaces_unannotated_insert_and_keeps_extra_tga(tmp_path):
    req = CloningRequest(
        project_name="nr4a1_deposit_gibson",
        gene_symbol="NR4A1",
        organism="Homo sapiens",
        accession=str(NR4A1),
        vector_name="Addgene #42634 Pet28a_Synthetic_Human_H2A.1",
        vector_file=str(DEPOSIT),
        strategy="overlap",
        overlap_engine="gibson",
        homology_length=22,
        keep_native_stop=True,
        want_n_terminal_tag=False,
        want_c_terminal_tag=False,
        outdir=str(tmp_path),
    )
    res = run(req, progress=lambda *a, **k: None)
    assert res["construct_len"] == 7041
    assert res["failed_checks"] == []
    assert res["blocking"] == []

    # Verify H2A.1 sequence is absent and extra TGA before NotI is retained.
    dep_seq = str(SeqIO.read(str(DEPOSIT), "genbank").seq).upper()
    h2a1_seq = dep_seq[5069:5462]
    rec_seq = str(SeqIO.read(str(Path(res["outdir"]) / "sequences" / "recombinant_plasmid.fasta"), "fasta").seq).upper()
    assert h2a1_seq not in rec_seq
    assert "TGATGAGCGGCCGC" in rec_seq  # native TGA + preserved extra TGA + NotI
