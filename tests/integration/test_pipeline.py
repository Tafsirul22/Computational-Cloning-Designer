"""Tests for the full design package: scoring, assembly, primers, run output."""

from __future__ import annotations

import zipfile
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from ccd import assemble, enzymes, primers, verify
from ccd.inputs import CloningRequest
from ccd.pipeline import _cassette_window, _orf_start, run

VECTOR = "tests/marker/fixtures/OL989372_pET28a_derivative.gb"
MRNA = "tests/marker/fixtures/NM_024334.gb"


@pytest.fixture(scope="module")
def vseq():
    return str(SeqIO.read(VECTOR, "genbank").seq).upper()


@pytest.fixture(scope="module")
def cds():
    m = SeqIO.read(MRNA, "genbank")
    f = next(x for x in m.features if x.type == "CDS")
    return str(f.extract(m.seq)).upper()


# ---------------------------------------------------------------- scoring

def test_weights_sum_to_one_hundred():
    assert sum(enzymes.WEIGHTS.values()) == 100


def test_formula_text_lists_every_weight():
    txt = enzymes.formula_text()
    for k in enzymes.WEIGHTS:
        assert k in txt


def test_score_never_exceeds_one_hundred(vseq, cds):
    pairs, _ = enzymes.rank_pairs(
        cds, vseq, protected=[], vector_len=len(vseq),
        shortlist=("NdeI", "XhoI", "XbaI", "EcoRI"))
    assert pairs
    assert all(0 <= p.score <= 100 for p in pairs)


def test_rejected_pair_is_never_ranked_above_an_accepted_one(vseq, cds):
    v = SeqIO.read(VECTOR, "genbank")
    from ccd.pipeline import _protected
    pairs, _ = enzymes.rank_pairs(
        cds, vseq, protected=_protected(v), vector_len=len(vseq),
        window=_cassette_window(v))
    verdicts = [p.passed for p in pairs]
    assert verdicts == sorted(verdicts, reverse=True)


# ------------------------------------------------- the central hard filter

def test_xbai_xhoi_rejected_for_removing_the_rbs(vseq, cds):
    """AUDIT.md G-01, enforced by the engine rather than by a human reading
    the map."""
    v = SeqIO.read(VECTOR, "genbank")
    from ccd.pipeline import _protected
    up = enzymes.facts_for("XbaI", cds, vseq)
    dn = enzymes.facts_for("XhoI", cds, vseq)
    res = enzymes.evaluate_pair(
        up, dn, vector_len=len(vseq), protected=_protected(v),
        window=None, require_directional=True,
        require_availability=False, tag_frame_ok=True)
    assert not res.passed
    assert "RBS" in " ".join(res.damaged_features)


def test_ndei_xhoi_is_accepted(vseq, cds):
    v = SeqIO.read(VECTOR, "genbank")
    from ccd.pipeline import _protected
    res = enzymes.evaluate_pair(
        enzymes.facts_for("NdeI", cds, vseq),
        enzymes.facts_for("XhoI", cds, vseq),
        vector_len=len(vseq), protected=_protected(v),
        window=_cassette_window(v), require_directional=True,
        require_availability=False, tag_frame_ok=True)
    assert res.passed, res.reasons


def test_cassette_window_is_inferred():
    v = SeqIO.read(VECTOR, "genbank")
    w = _cassette_window(v)
    assert w is not None
    lo, hi = w
    assert lo < hi
    # the window must contain the MCS sites it is meant to bracket
    from Bio import Restriction as R
    assert lo <= R.NdeI.search(v.seq, linear=False)[0] <= hi
    assert lo <= R.XhoI.search(v.seq, linear=False)[0] <= hi


def test_window_excludes_backbone_sites(vseq, cds):
    """Without the window, any two unique backbone sites qualify."""
    v = SeqIO.read(VECTOR, "genbank")
    from ccd.pipeline import _protected
    prot = _protected(v)
    far = enzymes.evaluate_pair(
        enzymes.facts_for("HpaI", cds, vseq),
        enzymes.facts_for("MluI", cds, vseq),
        vector_len=len(vseq), protected=prot,
        window=_cassette_window(v), require_directional=True,
        require_availability=False, tag_frame_ok=True)
    assert not far.passed
    assert any("outside the declared insertion window" in r
               for r in far.reasons)


def test_addgene_availability_filter(vseq, cds):
    res = enzymes.evaluate_pair(
        enzymes.facts_for("NdeI", cds, vseq),
        enzymes.facts_for("XhoI", cds, vseq),
        vector_len=len(vseq), protected=[], window=None,
        require_directional=True, require_availability=True,
        tag_frame_ok=True)
    assert not res.passed
    assert any("Addgene Open Enzyme" in r for r in res.reasons)


# ------------------------------------------------------------- assembly

def test_tailed_fragment_regenerates_both_sites(cds):
    frag, amp = assemble.prepare_insert_fragment(cds[:-3], "NdeI", "XhoI")
    assert frag.startswith("TATG")
    assert frag.endswith("C")
    assert "CATATG" in amp and "CTCGAG" in amp


def test_fragment_start_codon_is_not_duplicated(cds):
    """NdeI's site supplies an ATG; keeping the insert's own would add a Met."""
    frag, _ = assemble.prepare_insert_fragment(cds[:-3], "NdeI", "XhoI")
    assert not frag.startswith("TATGATG")


def test_insert_with_an_internal_site_is_refused(cds):
    """GAPDH carries an internal XbaI site, so the tailed amplicon would carry
    two and the fragment is undefined."""
    g = SeqIO.read("tests/marker/fixtures/NM_002046.gb", "genbank")
    gcds = str(next(f for f in g.features
                    if f.type == "CDS").extract(g.seq)).upper()
    with pytest.raises(ValueError, match="exactly one"):
        assemble.prepare_insert_fragment(gcds[:-3], "XbaI", "XhoI")


def test_construct_reconstitutes_the_tagged_reading_frame(vseq, cds):
    frag, _ = assemble.prepare_insert_fragment(cds[:-3], "NdeI", "XhoI")
    c = assemble.build(vector=vseq, insert=frag, upstream="NdeI",
                       downstream="XhoI", name="test")
    pep = str(Seq(cds[:-3]).translate())
    assemble.validate(c, insert=frag, vector=vseq, expect_n_tag=True,
                      expect_c_tag=True, orf_start=_orf_start(vseq),
                      insert_peptide=pep)
    assert c.failed == [], [f[0] for f in c.failed]
    assert c.n_terminal_fusion == "MGSSHHHHHHSSGLVPRGSH"
    assert c.c_terminal_fusion == "LEHHHHHH"


def test_junctions_restore_the_recognition_sequences(vseq, cds):
    frag, _ = assemble.prepare_insert_fragment(cds[:-3], "NdeI", "XhoI")
    c = assemble.build(vector=vseq, insert=frag, upstream="NdeI",
                       downstream="XhoI", name="test")
    assert "CATATG" in c.junction_5.replace("|", "")
    assert "CTCGAG" in c.junction_3.replace("|", "")


def test_construct_length_arithmetic(vseq, cds):
    frag, _ = assemble.prepare_insert_fragment(cds[:-3], "NdeI", "XhoI")
    c = assemble.build(vector=vseq, insert=frag, upstream="NdeI",
                       downstream="XhoI", name="test")
    assert c.length == len(vseq) - c.excised_len + len(frag)


# -------------------------------------------------------------- primers

def test_five_candidates_per_direction(cds):
    f = primers.design_candidates(cds, direction="forward", n=5)
    r = primers.design_candidates(cds, direction="reverse", n=5)
    assert len(f) == len(r) == 5
    assert [p.name for p in f] == ["F1", "F2", "F3", "F4", "F5"]
    assert [p.name for p in r] == ["R1", "R2", "R3", "R4", "R5"]


def test_candidates_are_anchored_at_the_cds_termini(cds):
    for p in primers.design_candidates(cds, direction="forward", n=5):
        assert cds.startswith(p.anneal)
    core = cds[:-3]
    for p in primers.design_candidates(cds, direction="reverse", n=5):
        assert core.endswith(str(Seq(p.anneal).reverse_complement()))


def test_candidates_are_ranked_by_score(cds):
    f = primers.design_candidates(cds, direction="forward", n=5)
    assert [p.score for p in f] == sorted((p.score for p in f), reverse=True)


def test_every_primer_carries_full_metrics(cds):
    for p in primers.design_candidates(cds, direction="forward", n=3):
        row = p.row()
        for k in ("tm", "gc", "hairpin_tm", "homodimer_tm", "score"):
            assert isinstance(row[k], float)


def test_cloning_tail_is_prepended_not_annealed(cds):
    p = primers.design_candidates(cds, direction="forward", n=1)[0]
    primers.add_cloning_tail(p, site="CATATG", leader="TTTT")
    assert p.full == "TTTTCATATG" + p.anneal
    assert p.length == len(p.anneal) + 10


def test_pair_report_ranks_and_flags(cds):
    f = primers.design_candidates(cds, direction="forward", n=3)
    r = primers.design_candidates(cds, direction="reverse", n=3)
    for p in f:
        primers.add_cloning_tail(p, site="CATATG", leader="TTTT")
    for p in r:
        primers.add_cloning_tail(p, site="CTCGAG", leader="TTTT")
    rows = primers.pair_report(f, r, len(cds) - 3)
    assert len(rows) == 9
    assert [x["pair_score"] for x in rows] == sorted(
        (x["pair_score"] for x in rows), reverse=True)
    assert all("amplicon_bp" in x for x in rows)


# ------------------------------------------------------- full pipeline run

@pytest.fixture(scope="module")
def corrected_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("ccd_corrected")
    req = CloningRequest(
        project_name="pytest_corrected", gene_symbol="TMEM43",
        accession=str(Path(MRNA).resolve()), vector_file=str(Path(VECTOR).resolve()),
        vector_name="pET-28a(+) derivative", keep_native_stop=False,
        outdir=str(out))
    return run(req, progress=lambda *a, **k: None)


def test_run_selects_the_corrected_pair(corrected_run):
    assert corrected_run["chosen_pair"] == "NdeI + XhoI"
    assert corrected_run["chosen_passed"]
    assert corrected_run["failed_checks"] == []
    assert corrected_run["blocking"] == []


def test_run_emits_the_zip_with_every_expected_artefact(corrected_run):
    z = Path(corrected_run["zip"])
    assert z.exists()
    names = zipfile.ZipFile(z).namelist()
    for needle in ("_report.docx", "MANIFEST.csv",
                   "figures/fig_recombinant.png",
                   "figures/fig_vector_before.png",
                   "figures/fig_digest_gel.png",
                   "figures/fig_primer_map.png",
                   "figures/fig_enzyme_scores.png",
                   "figures/fig_sanger_coverage.png",
                   "figures/fig_cassette.png",
                   "tables/primer_candidates.csv",
                   "tables/enzyme_pairs_ranked.csv",
                   "tables/construct_validation.csv",
                   "tables/provenance.csv",
                   "sequences/recombinant_plasmid.fasta",
                   "sequences/tailed_amplicon.fasta"):
        assert any(n.endswith(needle) for n in names), needle


def test_every_figure_is_exported_as_png_and_svg(corrected_run):
    names = zipfile.ZipFile(Path(corrected_run["zip"])).namelist()
    pngs = {n[:-4] for n in names if n.endswith(".png")}
    svgs = {n[:-4] for n in names if n.endswith(".svg")}
    assert pngs and pngs == svgs


def test_figures_are_not_blank(corrected_run):
    z = zipfile.ZipFile(Path(corrected_run["zip"]))
    for i in z.infolist():
        if i.filename.endswith(".png"):
            assert i.file_size > 20_000, i.filename


def test_manifest_checksums_every_file(corrected_run):
    import csv
    root = Path(corrected_run["outdir"])
    rows = list(csv.DictReader((root / "MANIFEST.csv").open(encoding="utf-8")))
    assert len(rows) > 25
    assert all(len(r["sha256"]) == 16 for r in rows)


def test_marker_preset_is_still_a_dual_fixture(tmp_path):
    """The reference XbaI/XhoI design must be rejected by the engine and must
    fail the construct checks. A run where it passes is a regression."""
    req = CloningRequest(
        project_name="pytest_marker", gene_symbol="TMEM43",
        accession=str(Path(MRNA).resolve()), vector_file=str(Path(VECTOR).resolve()),
        forward_enzyme="XbaI", reverse_enzyme="XhoI",
        keep_native_stop=True, outdir=str(tmp_path))
    res = run(req, progress=lambda *a, **k: None)
    assert res["chosen_pair"] == "XbaI + XhoI"
    assert not res["chosen_passed"]
    assert res["blocking"]
    assert "N-terminal tag in frame" in res["failed_checks"]
    assert "C-terminal tag fused" in res["failed_checks"]


# ------------------------------------------- regressions found by inspection

def test_inverted_pair_ordering_is_rejected(vseq, cds):
    """`XhoI + NdeI` scores identically to `NdeI + XhoI` but would ligate the
    insert backwards. Both orderings used to be reported as accepted."""
    v = SeqIO.read(VECTOR, "genbank")
    from ccd.pipeline import _protected
    res = enzymes.evaluate_pair(
        enzymes.facts_for("XhoI", cds, vseq),
        enzymes.facts_for("NdeI", cds, vseq),
        vector_len=len(vseq), protected=_protected(v),
        window=_cassette_window(v), require_directional=True,
        require_availability=False, tag_frame_ok=True)
    assert not res.passed
    assert any("invert the insert" in r for r in res.reasons)


def test_isoschizomers_are_collapsed_to_one_representative():
    names = enzymes.candidate_enzymes()
    from Bio import Restriction as R
    sigs = [getattr(R, n).elucidate() for n in names]
    assert len(sigs) == len(set(sigs))


def test_shortlist_is_never_collapsed():
    """An explicit shortlist is the user's choice and must survive intact."""
    got = enzymes.candidate_enzymes(shortlist=("NdeI", "FauNDI", "XhoI"))
    assert set(got) == {"NdeI", "FauNDI", "XhoI"}


def test_sanger_plan_reports_read_direction():
    reads, _ = verify.sanger_plan(
        6000, 2000, 3200,
        [("fwd", 1800, 1), ("rev", 3400, -1)])
    assert [r[3] for r in reads] == [1, -1]
    rev = next(r for r in reads if r[0] == "rev")
    assert rev[1] < rev[2] <= 3400          # span still ascends
    assert rev[2] <= 3400 - verify.SANGER_DEAD_ZONE


def test_frequent_cutter_does_not_blow_up_the_figure(tmp_path):
    """A 200-site enzyme once produced a 231-inch-wide PNG because every
    position was written into one label."""
    from ccd import figures as F
    out = F.insert_restriction_map(
        tmp_path, "wide", length=1200,
        cutters={"FreqI": list(range(5, 1200, 6))},
        non_cutters=[f"Enz{i}I" for i in range(400)],
        number="Figure 1", title="t", subtitle="s")
    from PIL import Image
    w, h = Image.open(out[0]).size
    assert w < 6000 and h < 6000, (w, h)


def test_all_run_figures_have_sane_dimensions(corrected_run):
    from PIL import Image
    for p in Path(corrected_run["outdir"]).glob("figures/*.png"):
        w, h = Image.open(p).size
        assert 900 < w < 6000, (p.name, w)
        assert 600 < h < 6000, (p.name, h)


def test_bad_cds_span_reprompts_instead_of_crashing(monkeypatch, capsys):
    from ccd import inputs
    answers = iter(["abc", "500..100", "1..100", "143..1345"])
    monkeypatch.setattr("builtins.input", lambda *_: next(answers))
    assert inputs._ask_span("span") == (143, 1345)
    out = capsys.readouterr().out
    assert "Could not read that" in out
    assert "must exceed start" in out
    assert "whole number of" in out


def test_blank_cds_span_means_use_the_annotation(monkeypatch):
    from ccd import inputs
    monkeypatch.setattr("builtins.input", lambda *_: "")
    assert inputs._ask_span("span") is None


def test_truncated_orf_fails_open_reading_frame_check(tmp_path):
    """A 5 aa ORF in a construct with a 1,209 bp insert must FAIL the open
    reading frame check rather than passing just because a stop exists."""
    import csv
    req = CloningRequest(
        project_name="pytest_trunc_orf", gene_symbol="TMEM43",
        accession=str(Path(MRNA).resolve()),
        vector_file=str(Path(VECTOR).resolve()),
        forward_enzyme="XbaI", reverse_enzyme="XhoI",
        keep_native_stop=True, outdir=str(tmp_path))
    res = run(req, progress=lambda *a, **k: None)
    assert "open reading frame" in res["failed_checks"]
    rows = list(csv.DictReader(
        (Path(res["outdir"]) / "tables" / "construct_validation.csv").open(
            encoding="utf-8")))
    orf_row = next(r for r in rows if r["check"] == "open reading frame")
    assert orf_row["result"] == "FAIL"
    assert "truncated" in orf_row["detail"]


def test_rejected_requested_pair_keeps_sorted_rank_and_is_marked(tmp_path):
    """A rejected user-requested pair must not be forced to rank 1 ahead of
    accepted pairs; it keeps its sorted rank and is marked requested=yes."""
    import csv
    req = CloningRequest(
        project_name="pytest_rank_order", gene_symbol="TMEM43",
        accession=str(Path(MRNA).resolve()),
        vector_file=str(Path(VECTOR).resolve()),
        forward_enzyme="XbaI", reverse_enzyme="XhoI",
        keep_native_stop=True, outdir=str(tmp_path))
    res = run(req, progress=lambda *a, **k: None)
    assert res["chosen_pair"] == "XbaI + XhoI"
    assert not res["chosen_passed"]
    rows = list(csv.DictReader(
        (Path(res["outdir"]) / "tables" / "enzyme_pairs_ranked.csv").open(
            encoding="utf-8")))
    req_row = next(r for r in rows if r["pair"] == "XbaI + XhoI")
    assert int(req_row["rank"]) > 1
    assert req_row["requested"] == "yes"
    assert req_row["verdict"] == "REJECTED"
    accepted_ranks = [int(r["rank"]) for r in rows if r["verdict"] == "accepted"]
    rejected_ranks = [int(r["rank"]) for r in rows if r["verdict"] == "REJECTED"]
    assert accepted_ranks and rejected_ranks
    assert max(accepted_ranks) < min(rejected_ranks)


def test_interactive_prompt_uses_cli_outdir_as_default(tmp_path, monkeypatch):
    """Passing --outdir on the CLI must set the default shown at the Output
    directory prompt, and pressing Enter must write into that directory."""
    import run_designer
    prompts: list[str] = []

    def fake_input(prompt=""):
        prompts.append(prompt)
        if "NCBI nucleotide accession" in prompt:
            return str(Path(MRNA).resolve())
        if "Vector GenBank file" in prompt:
            return str(Path(VECTOR).resolve())
        return ""

    monkeypatch.setattr("builtins.input", fake_input)
    rc = run_designer.main(["--outdir", str(tmp_path), "--quiet"])
    assert rc == 0
    assert any(f"Output directory [{tmp_path}]" in p for p in prompts)
    assert (tmp_path / "BTE401_TMEM43_cloning").is_dir()


def test_primer_tm_penalty_is_not_capped_at_25():
    """GC-rich templates (TP53) push forward primers >6.25 C above 60 C;
    removing the 25-point cap must keep all five scores distinct."""
    g = SeqIO.read("tests/marker/fixtures/NM_000546.gb", "genbank")
    tp53_cds = str(next(f for f in g.features
                        if f.type == "CDS").extract(g.seq)).upper()
    fwd = primers.design_candidates(tp53_cds, direction="forward", n=5)
    assert len(fwd) == 5
    assert len({p.score for p in fwd}) == 5
    assert [p.score for p in fwd] == sorted((p.score for p in fwd), reverse=True)


def test_primer_map_legend_does_not_overlap_footer(tmp_path, monkeypatch):
    """Legend and provenance footer must not overlap at 3, 5, or 8 candidates."""
    from ccd import figures as F
    captured = {}

    def spy_save(fig, outdir, stem, formats=("png", "svg")):
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        captured["leg"] = fig.legends[0].get_window_extent(renderer)
        captured["prov"] = fig.texts[-1].get_window_extent(renderer)
        return F.save.__wrapped__(fig, outdir, stem, formats) if hasattr(
            F.save, "__wrapped__") else []

    import matplotlib.pyplot as plt
    orig_save = F.save

    def wrap_save(fig, outdir, stem, formats=("png", "svg")):
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        captured["leg"] = fig.legends[0].get_window_extent(renderer)
        captured["prov"] = fig.texts[-1].get_window_extent(renderer)
        plt.close(fig)
        return [outdir / f"{stem}.png"]

    monkeypatch.setattr(F, "save", wrap_save)
    for n in (3, 5, 8):
        rows = [{"name": f"F{i+1}", "anneal_len": 18 + i, "tail_len": 10,
                 "tm": 60.0 + i * 0.5} for i in range(n)]
        F.primer_map(tmp_path, f"pm_{n}", core_len=1200,
                     forwards=rows, reverses=rows,
                     number="Figure 2", title="Primer placement",
                     subtitle="Primer3", note="Computed by CCD from NM_024334")
        assert captured["leg"].y0 > captured["prov"].y1, (
            f"n={n}: legend y0={captured['leg'].y0:.1f} <= "
            f"footer y1={captured['prov'].y1:.1f}")


def test_enzyme_score_chart_shortens_reasons_on_word_boundary(tmp_path, monkeypatch):
    """Long rejection reasons must break on a word boundary and end with '…'."""
    from ccd import figures as F
    import matplotlib.pyplot as plt

    texts = []

    def wrap_save(fig, outdir, stem, formats=("png", "svg")):
        for t in fig.axes[0].texts:
            texts.append(t.get_text())
        plt.close(fig)
        return [outdir / f"{stem}.png"]

    monkeypatch.setattr(F, "save", wrap_save)
    long_reason = ("HpaI site at 3,741 lies outside the declared insertion "
                   "window 4,675-6,763")
    F.enzyme_score_chart(
        tmp_path, "es",
        rows=[{"pair": "HpaI + MluI", "score": 95.1, "passed": False,
               "reason": long_reason}],
        number="Figure 3", title="Ranked enzyme pairs")
    rej = [t for t in texts if t.startswith("rejected — ")]
    assert len(rej) == 1
    assert rej[0].endswith("…")
    body = rej[0].removeprefix("rejected — ").removesuffix("…")
    assert long_reason.startswith(body + " "), f"mid-word cut: {rej[0]!r}"


def test_enzyme_score_chart_includes_low_ranked_requested_pair(tmp_path, monkeypatch):
    """In bte401, XbaI + XhoI ranks #41 and must still appear on
    fig_enzyme_scores.png with its true rank and requested marker."""
    from ccd import figures as F
    import matplotlib.pyplot as plt

    captured = {}

    def wrap_save(fig, outdir, stem, formats=("png", "svg")):
        if stem == "fig_enzyme_scores":
            ax = fig.axes[0]
            captured["labels"] = [t.get_text() for t in ax.get_yticklabels()]
            captured["texts"] = [t.get_text() for t in ax.texts]
        plt.close(fig)
        return [outdir / f"{stem}.png"]

    monkeypatch.setattr(F, "save", wrap_save)
    req = CloningRequest(
        project_name="pytest_chart_req", gene_symbol="TMEM43",
        accession=str(Path(MRNA).resolve()),
        vector_file=str(Path(VECTOR).resolve()),
        forward_enzyme="XbaI", reverse_enzyme="XhoI",
        keep_native_stop=True, outdir=str(tmp_path))
    run(req, progress=lambda *a, **k: None)
    assert any("#41 XbaI + XhoI (requested)" in lbl for lbl in captured["labels"])
    assert any("outside top 12" in t for t in captured["texts"])


def test_simulated_gel_lane_headers_do_not_overlap_title_block(tmp_path, monkeypatch):
    """Gel lane headers at y=1.025 must sit strictly below the title_block
    subtitle at 3, 5, and 7 lanes."""
    from ccd import figures as F
    import matplotlib.pyplot as plt

    captured = {}

    def wrap_save(fig, outdir, stem, formats=("png", "svg")):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        # First 3 fig.texts are eyebrow, title, subtitle from title_block()
        title_texts = fig.texts[:3]
        captured["hdr_y0"] = min(t.get_window_extent(r).y0 for t in title_texts)
        ax = fig.axes[0]
        lane_headers = [t for t in ax.texts if t.get_position()[1] > 1.0]
        captured["lane_y1"] = max(t.get_window_extent(r).y1 for t in lane_headers)
        plt.close(fig)
        return [outdir / f"{stem}.png"]

    monkeypatch.setattr(F, "save", wrap_save)
    for n_lanes in (2, 4, 6):  # +1 ladder = 3, 5, 7 lanes
        lanes = [(f"lane {i+1}", [1200, 5200]) for i in range(n_lanes)]
        F.simulated_gel(
            tmp_path, f"gel_{n_lanes}", lanes=lanes,
            number="Figure 7", title="Predicted diagnostic digest",
            subtitle="1 % agarose, 1 kb ladder · in-silico prediction")
        assert captured["lane_y1"] < captured["hdr_y0"], (
            f"lanes={n_lanes+1}: lane_y1={captured['lane_y1']:.1f} >= "
            f"hdr_y0={captured['hdr_y0']:.1f}")


def test_primer_map_subplot_titles_do_not_overlap_title_block(tmp_path, monkeypatch):
    """Primer-map subplot titles must sit strictly below the title_block
    subtitle at 3, 5, and 8 candidates."""
    from ccd import figures as F
    import matplotlib.pyplot as plt

    captured = {}

    def wrap_save(fig, outdir, stem, formats=("png", "svg")):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        title_texts = fig.texts[:3]
        captured["hdr_y0"] = min(t.get_window_extent(r).y0 for t in title_texts)
        captured["sub_y1"] = max(
            ax.title.get_window_extent(r).y1 for ax in fig.axes)
        plt.close(fig)
        return [outdir / f"{stem}.png"]

    monkeypatch.setattr(F, "save", wrap_save)
    for n in (3, 5, 8):
        rows = [{"name": f"F{i+1}", "anneal_len": 18 + i, "tail_len": 10,
                 "tm": 60.0 + i * 0.5} for i in range(n)]
        F.primer_map(
            tmp_path, f"pm_{n}", core_len=1200,
            forwards=rows, reverses=rows,
            number="Figure 2", title="Primer placement at the insert termini",
            subtitle="Primer3 nearest-neighbour; Na+ 50 mM, Mg2+ 1.5 mM")
        assert captured["sub_y1"] < captured["hdr_y0"], (
            f"n={n}: sub_y1={captured['sub_y1']:.1f} >= "
            f"hdr_y0={captured['hdr_y0']:.1f}")
