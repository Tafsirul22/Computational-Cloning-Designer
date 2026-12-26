"""Rung 5 in the pipeline: proposing a vector when no backbone fits.

This rung is different from the others in kind, not degree. Rungs 1-4 adapt
the insert to a backbone that exists; this one replaces the backbone, so the
vector sequence, its protected parts and its insertion window all have to
change together. Leaving any of them pointing at the donor would let a
cloning cut land in the origin, which is why most of these tests are about
the switch rather than about the proposal.
"""

from __future__ import annotations

import random
from pathlib import Path

from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from ccd.inputs import CloningRequest
from ccd.pipeline import (_downstream_remainder, _orf_start,
                          _upstream_remainder, run)

VECTOR = (Path(__file__).resolve().parents[1] / "marker" / "fixtures"
          / "Addgene_42634_DEPOSITOR_FULL.gb")
STOP_FREE = [c for c in (a + b + d for a in "ACGT" for b in "ACGT"
                         for d in "ACGT") if c not in ("TAA", "TAG", "TGA")]
# Legitimately absent from a proposed backbone: it carries no affinity tag.
NO_TAG = {"N-terminal tag in frame", "C-terminal tag fused"}


def _gene(n_codons: int = 900, seed: int = 17) -> str:
    rnd = random.Random(seed)
    return ("ATG" + "".join(rnd.choice(STOP_FREE) for _ in range(n_codons))
            + "TAA")


def _run(tmp_path, cds, **kw):
    rec = SeqRecord(Seq(cds), id="G", name="G", description="g",
                    annotations={"molecule_type": "DNA",
                                 "organism": "synthetic"})
    rec.features.append(SeqFeature(FeatureLocation(0, len(cds)), type="CDS",
                                   qualifiers={"gene": ["G"],
                                               "label": ["G"]}))
    gb = tmp_path / "g.gb"
    SeqIO.write(rec, str(gb), "genbank")
    req = CloningRequest(
        project_name="g", gene_symbol="G", organism="synthetic",
        accession=str(gb), vector_name="donor", vector_file=str(VECTOR),
        strategy="restriction", keep_native_stop=True,
        outdir=str(tmp_path / "out"), **kw)
    return run(req, progress=lambda *a, **k: None)


def _forced(tmp_path, cds):
    """Deny rungs 3 and 4 so a gene with no conventional pair reaches rung 5."""
    return _run(tmp_path, cds, allow_type_iis=False,
                allow_domestication=False)


# ------------------------------------------------- the remainder arithmetic

def test_the_upstream_remainder_is_read_off_the_enzyme():
    """Ligation regenerates the site, so the fragment opens with the bases
    after the cut: CTAGA for XbaI, TCGAC for SalI."""
    assert _upstream_remainder("XbaI") == 5
    assert _upstream_remainder("SalI") == 5
    assert _upstream_remainder("NotI") == 6
    assert _upstream_remainder("nonsense") == 0


def test_the_downstream_remainder_is_the_cut_offset():
    assert _downstream_remainder("NheI") == 1
    assert _downstream_remainder("XhoI") == 1
    assert _downstream_remainder("nonsense") == 0


def test_orf_start_can_be_pinned_to_a_known_rbs():
    """Unpinned it takes the first AAGGAG anywhere, which is only the real
    ribosome binding site by luck."""
    seq = "AAGGAG" + "CCC" + "ATG" + "AAACCC" + "ATG" + "AAA" * 5
    assert _orf_start(seq) == 10                 # first ATG after the decoy
    # pinned past it, the next ATG downstream is used instead
    assert _orf_start(seq, rbs_end=12) == 19
    # and when nothing follows the pin, it says so rather than guessing
    assert _orf_start("AAGGAGCCCATG", rbs_end=12) is None


# ----------------------------------------------------------- the rung fires

def test_rung_5_fires_only_when_the_rungs_above_cannot(tmp_path):
    """A gene the first rung handles must keep the real backbone. Proposing
    a synthetic vector when a stock one works would be the worst outcome
    here -- it turns a cheap experiment into an expensive one."""
    res = _run(tmp_path, _gene(300, seed=4))
    assert res["route"] == "restriction"
    assert res["denovo_vector"] is False
    assert res["denovo_vector_size"] is None


def test_rung_5_produces_a_validated_construct(tmp_path):
    res = _forced(tmp_path, _gene())
    assert res["route"] == "de_novo_vector"
    assert res["denovo_vector"] is True
    assert res["construct_len"]
    assert set(res["failed_checks"]) <= NO_TAG


def test_the_reading_frame_survives_the_proposed_backbone(tmp_path):
    """The bug this guards: the fragment carries part of each recognition
    site, so the start codon is not at the fragment's first base and the
    stop is not at its last. Both ends were off, and the construct read as
    truncated while being perfectly correct."""
    res = _forced(tmp_path, _gene())
    for name in ("open reading frame", "insert translated in frame",
                 "insert protein present in the reading frame"):
        assert name not in res["failed_checks"], name


def test_the_proposed_vector_is_written_out_so_it_can_be_ordered(tmp_path):
    res = _forced(tmp_path, _gene())
    seqs = Path(res["outdir"]) / "sequences"
    gb = seqs / "proposed_vector.gb"
    fa = seqs / "proposed_vector.fasta"
    assert gb.exists() and fa.exists()
    rec = SeqIO.read(str(gb), "genbank")
    assert len(rec.seq) == res["denovo_vector_size"]
    roles = {q["note"][0].replace("role: ", "")
             for f in rec.features for q in [f.qualifiers] if "note" in q}
    assert {"origin", "marker", "promoter", "rbs", "terminator",
            "mcs"} <= roles


def test_the_cloning_enzymes_spare_every_essential_part(tmp_path):
    """The switch has to carry the protected regions across. If it does not,
    a cut lands in the origin or the marker and the plasmid is dead."""
    res = _forced(tmp_path, _gene())
    rec = SeqIO.read(str(Path(res["outdir"]) / "sequences"
                         / "proposed_vector.gb"), "genbank")
    seq = str(rec.seq).upper()
    up, dn = [x.strip() for x in res["denovo_vector_pair"].split("+")]
    essential = [(int(f.location.start) + 1, int(f.location.end))
                 for f in rec.features
                 if "note" in f.qualifiers
                 and "role: mcs" not in f.qualifiers["note"][0]]
    for name in (up, dn):
        pos = getattr(R, name).search(Seq(seq), linear=False)
        assert len(pos) == 1, f"{name} cuts {len(pos)} times"
        assert not any(a <= pos[0] <= b for a, b in essential), name


def test_the_proposal_is_flagged_as_not_existing(tmp_path):
    import json
    res = _forced(tmp_path, _gene())
    ctx = json.loads((Path(res["outdir"]) / "analysis"
                      / "run_context.json").read_text(encoding="utf-8"))
    rows = ctx["tables"]["construct_checks"]
    key = [k for k in rows[0] if "check" in k.lower()][0]
    row = next(r for r in rows if "proposed, not obtained" in r[key])
    assert row["result"] == "FLAG"
    detail = " ".join(str(v) for v in row.values())
    assert "does not exist" in detail
    assert "synthesised" in detail


def test_rung_5_can_be_switched_off(tmp_path):
    res = _forced(tmp_path, _gene())
    assert res["denovo_vector"] is True          # premise
    (tmp_path / "off").mkdir(exist_ok=True)
    off = _run(tmp_path / "off", _gene(), allow_type_iis=False,
               allow_domestication=False, allow_denovo_vector=False)
    assert off["denovo_vector"] is False
    assert off["route"] != "de_novo_vector"


def test_the_cases_pinned_off_elsewhere_really_are_rescued(tmp_path):
    """Three older tests pin rung 5 off to stay about their own subject.

    That is only honest if rung 5 would genuinely have rescued them. Here
    the same situation runs with the rung enabled: the insert that blocks
    every conventional pair, with Type IIS denied, must come back with a
    proposed backbone and a validated construct rather than nothing.
    """
    from tests.integration.test_type_iis_escalation import _blocking_insert
    res = _run(tmp_path, _blocking_insert(), allow_type_iis=False,
               allow_domestication=False)
    assert res["route"] == "de_novo_vector"
    assert res["denovo_vector"] is True
    assert res["construct_len"]
    assert set(res["failed_checks"]) <= NO_TAG
