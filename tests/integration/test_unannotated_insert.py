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


def test_restriction_rejects_all_pairs_on_real_deposit(tmp_path):
    req = CloningRequest(
        project_name="nr4a1_deposit_rest",
        gene_symbol="NR4A1",
        organism="Homo sapiens",
        accession=str(NR4A1),
        vector_name="Addgene #42634 Pet28a_Synthetic_Human_H2A.1",
        vector_file=str(DEPOSIT),
        strategy="restriction",
        keep_native_stop=True,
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
