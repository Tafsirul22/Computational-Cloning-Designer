"""Tests for multi-format vector loading, G-07 leader validation,
overlap-strategy pipeline integration, and host expression feasibility.
"""

from __future__ import annotations

import struct
from pathlib import Path

import pytest
from Bio import SeqIO

from ccd import enzymes, expression, pipeline, retrieve
from ccd.inputs import CloningRequest

FIXTURES = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
MRNA = str(FIXTURES / "NM_024334.gb")
VEC_GB = str(FIXTURES / "OL989372_pET28a_derivative.gb")


def _write_minimal_snapgene_dna(path: Path, seq: bytes) -> None:
    hdr = b"\t" + struct.pack(">I", 14) + b"SnapGene" + struct.pack(">HHH", 1, 15, 15)
    pkt = b"\x00" + struct.pack(">I", 1 + len(seq)) + b"\x01" + seq
    path.write_bytes(hdr + pkt)


# ---------------------------------------------------------------------------
# 1. Multi-format vector loading (.dna, .fasta, missing path)
# ---------------------------------------------------------------------------

def test_load_snapgene_dna_and_fasta_vectors(tmp_path: Path):
    vec_rec = SeqIO.read(VEC_GB, "genbank")
    vec_bytes = str(vec_rec.seq).encode("ascii")

    dna_path = tmp_path / "pET28a_test.dna"
    _write_minimal_snapgene_dna(dna_path, vec_bytes)
    rec_dna, prov_dna = retrieve.load_or_fetch(str(dna_path), tmp_path / "cache")
    assert len(rec_dna.seq) == len(vec_rec.seq)
    assert rec_dna.id == "pET28a_test"
    assert "snapgene" in prov_dna.source

    fa_path = tmp_path / "pET28a_test.fasta"
    fa_path.write_text(f">pET28a_fa\n{vec_bytes.decode('ascii')}\n", encoding="utf-8")
    rec_fa, prov_fa = retrieve.load_or_fetch(str(fa_path), tmp_path / "cache")
    assert len(rec_fa.seq) == len(vec_rec.seq)
    assert "fasta" in prov_fa.source


def test_missing_local_sequence_path_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        retrieve.load_or_fetch(str(tmp_path / "nonexistent.dna"), tmp_path)


def test_pipeline_runs_with_snapgene_dna_vector(tmp_path: Path):
    vec_rec = SeqIO.read(VEC_GB, "genbank")
    dna_path = tmp_path / "vector_snapgene.dna"
    _write_minimal_snapgene_dna(dna_path, str(vec_rec.seq).encode("ascii"))

    req = CloningRequest(
        project_name="TMEM43_dna_vec",
        gene_symbol="TMEM43",
        accession=MRNA,
        vector_name="SnapGene pET28a",
        vector_file=str(dna_path),
        outdir=str(tmp_path / "out"),
    )
    res = pipeline.run(req, progress=lambda *a, **k: None)
    assert res["construct_len"] is not None
    assert res["report"].exists()
    assert res["zip"].exists()


# ---------------------------------------------------------------------------
# 2. G-07 enzyme-specific 5' leader validation & auto-selection
# ---------------------------------------------------------------------------

def test_g07_leader_validation_and_auto():
    assert enzymes.min_flanking_bases("NdeI")[0] == 6
    assert enzymes.min_flanking_bases("NotI")[0] == 8
    assert enzymes.min_flanking_bases("UnknownEnzXYZ")[0] == enzymes.DEFAULT_FLANKING_NT

    ldr, warn = enzymes.choose_leader("NdeI", "auto", "CATATG")
    assert len(ldr) >= 6
    assert not warn

    short_warn = enzymes.validate_leader("NdeI", "TTTT", "CATATG")
    assert any("shorter than NdeI minimum 6 nt" in w for w in short_warn)
    assert any("homopolymer" in w for w in short_warn)

    dam_warn = enzymes.validate_leader("XbaI", "ACGGGA", "TCTAGA")
    assert any("Dam methylation" in w for w in dam_warn)


# ---------------------------------------------------------------------------
# 3. Overlap-based assembly integrated into main pipeline
# ---------------------------------------------------------------------------

def test_pipeline_overlap_strategy_gibson(tmp_path: Path):
    req = CloningRequest(
        project_name="TMEM43_gibson",
        gene_symbol="TMEM43",
        accession=MRNA,
        vector_name="pET-28a(+) derivative",
        vector_file=VEC_GB,
        strategy="overlap",
        overlap_engine="gibson",
        homology_length=20,
        insertion_point=5130,
        resume_at=6673,
        outdir=str(tmp_path / "out"),
    )
    res = pipeline.run(req, progress=lambda *a, **k: None)
    assert res["strategy"] == "overlap"
    assert res["chosen_pair"] == "overlap:gibson"
    assert res["chosen_passed"] is True
    assert res["failed_checks"] == []
    assert res["construct_len"] is not None
    assert (res["outdir"] / "sequences" / "recombinant_plasmid.fasta").exists()
    assert (res["outdir"] / "tables" / "expression_feasibility.csv").exists()
    assert res["zip"].exists()


# ---------------------------------------------------------------------------
# 4. Host expression feasibility (G-23)
# ---------------------------------------------------------------------------

def test_expression_feasibility_optimal_vs_rare():
    optimal_ecoli = "ATG" + "CTGATCGTTACCGGTCAGAAATGA" * 10
    rep_opt = expression.analyze_expression(optimal_ecoli, "Escherichia coli BL21(DE3)")
    assert rep_opt.cai > 0.85
    assert rep_opt.rare_codon_count == 0
    assert rep_opt.verdict == "favorable"

    rare_ecoli = "ATG" + "AGGAGAATACTACCCCGAGGG" * 10 + "TAA"
    rep_rare = expression.analyze_expression(rare_ecoli, "Escherichia coli BL21(DE3)")
    assert rep_rare.cai < 0.30
    assert rep_rare.rare_codon_pct > 50.0
    assert rep_rare.rare_codon_clusters >= 1
    assert "challenging" in rep_rare.verdict
