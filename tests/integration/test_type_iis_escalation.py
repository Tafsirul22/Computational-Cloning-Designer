"""The pipeline escalates to Type IIS instead of reporting no design.

The insert below is the shape that defeats the conventional engine: a long
ORF carrying a site for each enzyme that would otherwise bracket the cassette.
Every conventional pair is then rejected on H1, and before this rung the run
ended with no design at all. The vector is still opened with ordinary
enzymes; only the insert's ends are built by PCR.
"""

from __future__ import annotations

import random
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from ccd import enzymes
from ccd.inputs import CloningRequest
from ccd.pipeline import _cassette_window, _protected, run

FIXTURES = Path(__file__).resolve().parents[1] / "marker" / "fixtures"
DEPOSIT = FIXTURES / "Addgene_42634_DEPOSITOR_FULL.gb"

FRAME_CHECKS = ("open reading frame", "insert translated in frame",
                "insert protein present in the reading frame")


def _blocking_insert() -> str:
    """A 4.5 kb ORF that carries a site for every usable vector cutter."""
    rnd = random.Random(20261226)
    codons = [c for c in (a + b + d for a in "ACGT" for b in "ACGT"
                          for d in "ACGT") if c not in ("TAA", "TAG", "TGA")]

    def blk(n: int) -> str:
        return "".join(rnd.choice(codons) for _ in range(n))

    # Each embedded site is codon-aligned and encodes no stop: TCT AGA,
    # GCG GCC GCA, CTC GAG, CTG CAG.
    return ("ATG" + blk(300) + "TCTAGA" + blk(300) + "GCGGCCGCA" + blk(300)
            + "CTCGAG" + blk(300) + "CTGCAG" + blk(300) + "TAA")


def _gene_file(path: Path, cds: str) -> Path:
    rec = SeqRecord(Seq(cds), id="HARDGENE", name="HARDGENE",
                    description="synthetic insert that blocks every pair",
                    annotations={"molecule_type": "mRNA",
                                 "organism": "Homo sapiens"})
    rec.features.append(SeqFeature(FeatureLocation(0, len(cds)), type="CDS",
                                   qualifiers={"gene": ["HARDGENE"],
                                               "label": ["HARDGENE"]}))
    SeqIO.write(rec, str(path), "genbank")
    return path


def _request(tmp_path: Path, **kw) -> CloningRequest:
    cds = _blocking_insert()
    gb = _gene_file(tmp_path / "hardgene.gb", cds)
    opts = dict(
        project_name="hardgene", gene_symbol="HARDGENE",
        organism="Homo sapiens", accession=str(gb),
        vector_name="Addgene #42634", vector_file=str(DEPOSIT),
        strategy="restriction", keep_native_stop=True,
        outdir=str(tmp_path / "out"),
    )
    opts.update(kw)
    return CloningRequest(**opts)


def test_the_insert_really_does_block_every_conventional_pair():
    """The premise of the whole rung, asserted rather than assumed."""
    cds = _blocking_insert()
    assert "*" not in str(Seq(cds[:-3]).translate())
    rec = SeqIO.read(str(DEPOSIT), "genbank")
    vec = str(rec.seq).upper()
    pairs, _ = enzymes.rank_pairs(
        cds, vec, protected=_protected(rec), vector_len=len(vec),
        window=_cassette_window(rec), restore_budget=60)
    assert not [p for p in pairs if p.passed]


def test_pipeline_escalates_and_builds_a_construct(tmp_path):
    res = run(_request(tmp_path), progress=lambda *a, **k: None)
    assert res["route"] == "type_iis"
    assert res["type_iis_enzyme"]
    assert res["chosen_pair"] and res["chosen_passed"]
    assert res["construct_len"] and res["construct_len"] > 5000
    assert not res["blocking"], res["blocking"]


def test_escalation_keeps_the_reading_frame(tmp_path):
    """The bug this guards: the fragment must carry the part of the upstream
    site the vector cannot supply. For XbaI that is CTAGA, not just the CTAG
    overhang, and dropping the final A shifts every downstream codon."""
    res = run(_request(tmp_path), progress=lambda *a, **k: None)
    failed = set(res["failed_checks"])
    assert not failed.intersection(FRAME_CHECKS), sorted(failed)


def test_the_chosen_enzyme_is_absent_from_the_insert(tmp_path):
    from Bio import Restriction as R
    cds = _blocking_insert()
    res = run(_request(tmp_path), progress=lambda *a, **k: None)
    enz = getattr(R, res["type_iis_enzyme"])
    assert not enz.search(Seq(cds), linear=True)


def test_alternatives_are_reported_so_the_user_is_not_stranded(tmp_path):
    res = run(_request(tmp_path), progress=lambda *a, **k: None)
    # every kept representative knows its interchangeable siblings; the field
    # must be present even when a given enzyme happens to have none
    assert isinstance(res["type_iis_alternatives"], list)


def test_escalation_can_be_switched_off(tmp_path):
    """With the rung disabled the run must report no design, not a worse one.

    `allow_denovo_vector` is pinned off as well. Rung 5 would otherwise
    propose a fresh backbone and succeed, which is right in itself but would
    stop this test saying anything about the Type IIS rung.
    """
    res = run(_request(tmp_path, allow_type_iis=False,
                       allow_denovo_vector=False),
              progress=lambda *a, **k: None)
    assert res["route"] == "restriction"
    assert res["type_iis_enzyme"] is None
    assert res["chosen_pair"] is None
    assert res["chosen_passed"] is False


def test_a_requested_pair_is_never_silently_overridden(tmp_path):
    """If the user names a pair, the run reports why it fails rather than
    quietly switching route behind their back."""
    res = run(_request(tmp_path, forward_enzyme="XbaI",
                       reverse_enzyme="XhoI"),
              progress=lambda *a, **k: None)
    assert res["route"] == "restriction"
    assert res["type_iis_enzyme"] is None
