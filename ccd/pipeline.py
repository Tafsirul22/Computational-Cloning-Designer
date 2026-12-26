"""End-to-end run: inputs in, a zipped deliverable out."""

from __future__ import annotations

import shutil
from dataclasses import asdict
from datetime import date
from pathlib import Path

from Bio import Restriction as R
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

from . import (SOFTWARE, agent_prompt, assemble, denovo, digest, domesticate,
               enzymes, expression, figures, goldengate, methylation, package,
               primers, report)
from . import retrieve
from .figures import Feat, Site
from .inputs import CloningRequest
from .style import feature_class, short_label


# --------------------------------------------------------------------------

def _cds_from(record, span, recovery_note: str = ""):
    if span:
        a, b = span
        feat = None
    else:
        feat = next((f for f in record.features if f.type == "CDS"), None)
        if feat is None:
            raise ValueError(_no_cds_message(record, recovery_note))
        a, b = int(feat.location.start) + 1, int(feat.location.end)
    return str(record.seq).upper()[a - 1:b], (a, b), feat


def _no_cds_message(record, recovery_note: str = "") -> str:
    """Say what went wrong, why, and what to type -- in both front ends.

    The old message named a CLI flag, which is no help at all in the desktop
    app where the field is called "CDS span". It also gave no coordinates, so
    the user had to go and look the CDS up on NCBI -- the one thing the tool
    is for.
    """
    lines = [f"{record.id} has no annotated coding sequence."]
    if recovery_note:
        lines.append(f"Tried to recover it: {recovery_note}.")
    if not any(f.type == "CDS" for f in record.features) and \
            not record.features:
        lines.append("A FASTA file carries only the sequence, with no "
                     "features of any kind. A GenBank (.gb) record of the "
                     "same accession carries the CDS.")
    orf = retrieve.longest_orf(str(record.seq))
    if orf:
        a, b = orf
        lines.append(f"The longest open reading frame runs {a}..{b} "
                     f"({b - a + 1:,} bp, {(b - a + 1) // 3 - 1:,} residues). "
                     f"If that is the coding sequence, enter it as the CDS "
                     f"span -- but check it first: the longest reading frame "
                     f"is usually the real one and occasionally is not.")
    lines.append('Set it in the desktop app\'s "CDS span" box as '
                 f'"{orf[0]}..{orf[1]}", or on the command line as '
                 f'--cds {orf[0]}..{orf[1]}.' if orf else
                 'Set it in the desktop app\'s "CDS span" box, or on the '
                 'command line with --cds start..end.')
    return " ".join(lines)


def _protected(record) -> list[tuple[str, int, int, str]]:
    out = []
    has_rbs_feat = False
    for f in record.features:
        if f.type in ("source", "gene"):
            continue
        raw = next((f.qualifiers[k][0] for k in
                    ("label", "note", "gene", "product")
                    if f.qualifiers.get(k)), "")
        if not raw:
            if f.type == "RBS":
                raw = "RBS"
            else:
                continue
        cls = feature_class(raw, f.type)
        if f.type == "RBS" or raw.upper() == "RBS":
            has_rbs_feat = True
        out.append((short_label(raw), int(f.location.start) + 1,
                    int(f.location.end), cls))
    # The RBS is often unannotated; find it from sequence so H5 can protect it.
    if not has_rbs_feat:
        seq = str(record.seq).upper()
        for motif in ("AAGGAGATATA", "AAGGAG", "AGGAGG"):
            i = seq.find(motif)
            if i >= 0:
                out.append(("RBS", i + 1, i + len(motif), "regulatory"))
                break
    return out


def _detect_unannotated_insert(
    seq: str, protected: list[tuple[str, int, int, str]],
    window: tuple[int, int] | None, *, min_bp: int = 150
) -> tuple[str, int, int, str] | None:
    """Detect an unannotated coding insert inside the expression cassette.

    SnapGene exports often omit a feature for the cloned insert (e.g.
    Addgene #42634). When no annotated 'insert' lies inside the cassette
    window, find the longest ATG->stop ORF starting after the RBS (and ending
    before any downstream tag/terminator) so H7 and overlap replacement cannot
    silently leave the old insert behind.
    """
    if not window:
        return None
    w0, w1 = window
    if any(cls == "insert" and w0 <= s and e <= w1 for _, s, e, cls in protected):
        return None
    # Start scanning after the annotated RBS if present.
    scan_start = w0
    rbs_ends = [e for nm, s, e, cls in protected
                if cls == "regulatory" and "RBS" in nm.upper() and w0 <= s <= w1]
    if rbs_ends:
        scan_start = max(scan_start, max(rbs_ends) + 1)
    # Stop before any downstream tag (e.g. optional C-terminal 6xHis).
    scan_end = w1
    tag_starts = [s for _, s, e, cls in protected
                  if cls == "tag" and scan_start < s <= w1]
    if tag_starts:
        scan_end = min(tag_starts) - 1
    stops = {"TAA", "TAG", "TGA"}
    best: tuple[int, int] | None = None
    i = scan_start - 1
    end0 = min(len(seq), scan_end)
    while i <= end0 - 3:
        if seq[i:i + 3] == "ATG":
            j = i + 3
            while j <= end0 - 3:
                if seq[j:j + 3] in stops:
                    span_len = (j + 3) - i
                    if span_len >= min_bp:
                        cand = (i + 1, j + 3)
                        if best is None or span_len > (best[1] - best[0] + 1):
                            best = cand
                    break
                j += 3
        i += 1
    if best is None:
        return None
    return ("unannotated insert (ORF)", best[0], best[1], "insert")


def _cassette_window(record) -> tuple[int, int] | None:
    """The transcription unit: promoter/RBS at one end, terminator at the
    other. An expression insert must land inside it, so this is a hard filter
    rather than a preference -- without it any two unique sites in the
    backbone qualify, and the engine will happily propose excising the origin
    of replication's neighbourhood because nothing protected sits there.
    """
    starts, ends = [], []
    for f in record.features:
        raw = next((f.qualifiers[k][0] for k in
                    ("label", "note", "gene", "product")
                    if f.qualifiers.get(k)), "")
        cls = feature_class(raw, f.type)
        s, e = int(f.location.start) + 1, int(f.location.end)
        if cls == "promoter":
            starts.append(e)
        elif cls == "terminator":
            ends.append(s)
    seq = str(record.seq).upper()
    for motif in ("AAGGAGATATA", "AAGGAG"):
        i = seq.find(motif)
        if i >= 0:
            starts.append(i + 1)
            break
    if not starts or not ends:
        return None
    lo, hi = min(starts), max(ends)
    return (lo, hi) if lo < hi else None


def _upstream_remainder(enzyme: str) -> int:
    """Bases of the upstream recognition sequence that stay on the insert.

    Ligation regenerates the site, so the fragment opens with everything
    after the top-strand cut -- CTAGA for XbaI, TCGAC for SalI. Those bases
    are not coding, so a start codon carried by the insert sits that far
    past the fragment's first base, not at it.
    """
    from Bio.Restriction import Restriction as _RR
    enz = getattr(_RR, enzyme, None)
    if enz is None:
        return 0
    return max(0, len(str(enz.site)) - (getattr(enz, "fst5", 0) or 0))


def _downstream_remainder(enzyme: str) -> int:
    """Bases of the downstream recognition sequence the insert keeps.

    The mirror of _upstream_remainder: the fragment ends with everything up
    to the top-strand cut, one G for NheI (G^CTAGC). Not coding either, so
    the reading frame is expected to stop before it.
    """
    from Bio.Restriction import Restriction as _RR
    enz = getattr(_RR, enzyme, None)
    if enz is None:
        return 0
    return max(0, getattr(enz, "fst5", 0) or 0)


def _orf_start(vector: str, rbs_end: int | None = None) -> int | None:
    """1-based position of the translation start codon: the first ATG after
    the ribosome binding site. Construct coordinates match vector coordinates
    here because the insertion lies downstream of it.

    `rbs_end` pins where the search begins. Without it the first AAGGAG
    anywhere in the plasmid is taken for the ribosome binding site, which is
    true of pET-28a by luck and false in general -- on a backbone whose KanR
    happens to contain AAGGAG the frame is read from inside the marker and
    every construct looks truncated. Pass the real position when it is
    known.
    """
    if rbs_end is not None:
        j = vector.find("ATG", rbs_end)
        return j + 1 if j >= 0 else None
    for motif in ("AAGGAGATATA", "AAGGAG", "AGGAGG"):
        i = vector.find(motif)
        if i >= 0:
            j = vector.find("ATG", i + len(motif))
            return j + 1 if j >= 0 else None
    return None



def _restore_segments(vseq: str, protected: list, window, chosen, facts,
                      budget: int) -> tuple[str, str]:
    """Vector context each primer tail must rebuild, top-strand orientation.

    The digest takes out everything between the two cuts, which is the old
    insert plus whatever sits between it and each recognition site -- often
    the ribosome binding site and its spacer. Copying those flanks onto the
    tails makes the ligated construct read exactly as the parent vector did.
    Returns ("", "") when restoration is off, unnecessary, or too long to put
    on a primer.
    """
    if not (budget > 0 and vseq and chosen and window and facts):
        return "", ""
    w0, w1 = window
    ins = next(((s, e) for nm, s, e, cls in protected
                if cls == "insert" and w0 <= s and e <= w1), None)
    if ins is None:
        return "", ""
    up_f, dn_f = facts.get(chosen.upstream), facts.get(chosen.downstream)
    if not (up_f and dn_f and up_f.vector_sites and dn_f.vector_sites):
        return "", ""
    _, up_end = enzymes.recognition_span(
        chosen.upstream, up_f.vector_sites[0], up_f.site)
    dn_start, _ = enzymes.recognition_span(
        chosen.downstream, dn_f.vector_sites[0], dn_f.site)
    ins_s, ins_e = ins
    up_seg = vseq[up_end:ins_s - 1] if ins_s - 1 > up_end else ""
    dn_seg = vseq[ins_e:dn_start - 1] if dn_start - 1 > ins_e else ""
    if len(up_seg) > budget or len(dn_seg) > budget:
        return "", ""
    return up_seg, dn_seg


def _leader_peptide(vector: str, cut: int, back: int = 66) -> str:
    """Translate the vector leader that runs into the insertion point, in the
    frame that reaches it without a stop."""
    lead = vector[max(0, cut - 1 - back):cut - 1]
    best = ""
    for off in range(3):
        f = lead[off:]
        pep = str(Seq(f[:len(f) // 3 * 3]).translate())
        if "*" not in pep and len(pep) > len(best):
            best = pep
    return best


def _downstream_peptide(vector: str, cut: int, fwd: int = 33) -> str:
    seg = vector[cut - 1:cut - 1 + fwd]
    return str(Seq(seg[:len(seg) // 3 * 3]).translate())


# --------------------------------------------------------------------------

def run(req: CloningRequest, *, progress=print) -> dict:
    out = Path(req.outdir) / req.project_name
    for sub in ("figures", "sequences", "tables", "analysis", "input"):
        (out / sub).mkdir(parents=True, exist_ok=True)

    provenance_rows: list[dict] = []
    blocking: list[str] = []
    figs: dict[str, Path] = {}
    captions: dict[str, str] = {}
    fignum = iter(range(1, 30))

    def nextfig() -> str:
        return f"Figure {next(fignum)}"

    # ---- 1. gene ---------------------------------------------------------
    progress("  [1/8] retrieving the gene record")
    # A gene symbol and a species is what people actually have; an accession
    # assumes they already know which of a gene's transcripts they want. When
    # no accession is given, resolve one -- restricted to curated RefSeq mRNA,
    # so the sequence is a spliced transcript. Genomic DNA would carry introns
    # that a bacterial host cannot remove.
    gene_candidates: list[dict] = []
    resolved_accession = req.accession
    if not (req.accession or "").strip():
        if not (req.gene_symbol or "").strip():
            raise ValueError("give either an accession or a gene symbol")
        progress(f"        no accession given; resolving {req.gene_symbol} "
                 f"in {req.organism}")
        gpath, prov, hits = retrieve.fetch_mrna_by_gene(
            req.gene_symbol, req.organism, out / "input", req.ncbi_api_key)
        gene_candidates = [{"accession": h.accession, "length": h.length,
                            "curated": "yes" if h.is_curated else
                                       "no (model-predicted)",
                            "title": h.title} for h in hits]
        resolved_accession = hits[0].accession
        rec = retrieve.read_sequence(gpath)
        progress(f"        chose {resolved_accession} of {len(hits)} "
                 f"candidate transcript(s)")
    else:
        rec, prov = retrieve.load_or_fetch(req.accession, out / "input")
    provenance_rows.append(prov.as_dict())

    # A FASTA has no features at all, so a record that came from one cannot
    # say where its CDS is. The accession in its header usually can.
    recovery_note = ""
    if not req.cds_span:
        rec, recovery_note = retrieve.annotate_if_bare(
            rec, out / "input", req.ncbi_api_key)
        if recovery_note:
            progress(f"        {recovery_note}")
    cds, span, cds_feat = _cds_from(rec, req.cds_span, recovery_note)
    protein = str(Seq(cds[:len(cds) // 3 * 3]).translate())
    ref_protein = (cds_feat.qualifiers.get("translation", [""])[0]
                   if cds_feat else "")
    organism = rec.annotations.get("organism", req.organism)

    package.write_fasta(out / "sequences" / f"{req.gene_symbol}_CDS.fasta",
                        f"{rec.id}|{req.gene_symbol}|CDS {span[0]}..{span[1]}",
                        cds)
    package.write_fasta(out / "sequences" / f"{req.gene_symbol}_protein.fasta",
                        f"{req.gene_symbol}|translated", protein.rstrip("*"))

    gene_table = [
        {"item": "Gene symbol", "value": req.gene_symbol},
        {"item": "Organism", "value": organism},
        {"item": "Accession (version)", "value": rec.id},
        {"item": "CDS coordinates (1-based, on the mRNA)",
         "value": f"{span[0]}..{span[1]}"},
        {"item": "CDS length", "value": f"{len(cds):,} bp"},
        {"item": "Codons", "value": f"{len(cds)//3}"},
        {"item": "Protein length",
         "value": f"{len(protein.rstrip('*'))} aa"},
        {"item": "GC content", "value": f"{100*gc_fraction(cds):.1f} %"},
        {"item": "Start / stop codon",
         "value": f"{cds[:3]} / {cds[-3:]}"},
        {"item": "Translation matches the record",
         "value": ("yes" if ref_protein and
                   protein.rstrip("*") == ref_protein else
                   "no reference translation on the record"
                   if not ref_protein else "NO — mismatch")},
        {"item": "Ambiguous bases",
         "value": str(sum(cds.count(b) for b in "NRYKMSWBDHV"))},
    ]

    expr_report = expression.analyze_expression(cds, req.expression_host)
    expression_rows = expr_report.rows()

    # ---- 2. vector -------------------------------------------------------
    progress("  [2/8] loading the vector")
    vec = vseq = None
    protected: list = []
    if req.vector_file:
        vec, vprov = retrieve.load_or_fetch(req.vector_file, out / "input")
        provenance_rows.append(vprov.as_dict())
        # Copy a local vector record in, so the package carries both inputs and
        # can be re-run or audited without the original machine.
        vpath = Path(req.vector_file)
        if vpath.exists():
            dest = out / "input" / vpath.name
            if vpath.resolve() != dest.resolve():
                shutil.copyfile(vpath, dest)
        vseq = str(vec.seq).upper()
        protected = _protected(vec)
    else:
        blocking.append(
            "no vector sequence supplied — enzyme ranking, assembly, "
            "construct maps and verification predictions are unavailable")

    # ---- 3. enzymes ------------------------------------------------------
    progress("  [3/8] screening restriction enzymes")
    pairs: list = []
    facts: dict = {}
    window = _cassette_window(vec) if vec else None
    replaced_insert_seq = ""
    replaced_insert_span: tuple[int, int] | None = None
    if window:
        progress(f"        expression cassette inferred: "
                 f"{window[0]:,}–{window[1]:,}")
    if vseq and window:
        existing_ins = [
            (nm, s, e) for nm, s, e, cls in protected
            if cls == "insert" and window[0] <= s and e <= window[1]
        ]
        if not existing_ins:
            auto_ins = _detect_unannotated_insert(vseq, protected, window)
            if auto_ins is not None:
                protected.append(auto_ins)
                existing_ins = [(auto_ins[0], auto_ins[1], auto_ins[2])]
                progress(
                    f"        unannotated insert detected in cassette: "
                    f"{auto_ins[1]:,}–{auto_ins[2]:,} "
                    f"({auto_ins[2] - auto_ins[1] + 1:,} bp)"
                )
        if existing_ins:
            _, is0, ie0 = existing_ins[0]
            replaced_insert_span = (is0, ie0)
            if ie0 - is0 + 1 >= 60:
                replaced_insert_seq = vseq[is0 - 1:ie0]
    if vseq:
        pairs, facts = enzymes.rank_pairs(
            cds, vseq, protected=protected, vector_len=len(vseq),
            shortlist=req.enzyme_shortlist,
            addgene_only=req.restrict_to_addgene_open,
            window=window,
            require_directional=req.directional,
            tag_frame_ok=req.want_n_terminal_tag,
            restore_budget=(req.max_restore_nt
                            if req.restore_removed_features else 0))

    requested_pair = (f"{req.forward_enzyme} + {req.reverse_enzyme}"
                      if req.forward_enzyme and req.reverse_enzyme else "")
    chosen = None
    if requested_pair:
        chosen = next((p for p in pairs
                       if p.upstream == req.forward_enzyme
                       and p.downstream == req.reverse_enzyme), None)
        if chosen is None and vseq:
            fu = enzymes.facts_for(req.forward_enzyme, cds, vseq)
            fd = enzymes.facts_for(req.reverse_enzyme, cds, vseq)
            if fu and fd:
                chosen = enzymes.evaluate_pair(
                    fu, fd, vector_len=len(vseq), protected=protected,
                    window=window, require_directional=req.directional,
                    require_availability=req.restrict_to_addgene_open,
                    tag_frame_ok=req.want_n_terminal_tag)
                pairs.append(chosen)
                pairs.sort(key=lambda r: (r.passed, r.score), reverse=True)
    if chosen is None:
        chosen = next((p for p in pairs if p.passed), None)

    # ---- escalation: Type IIS -------------------------------------------
    # Every pair above had to be absent from the insert, and for a long CDS
    # that excludes nearly everything -- 163 of 250 commercially available
    # enzymes cut inside the 4,443 bp CFTR CDS. A Type IIS enzyme cuts outside
    # its recognition sequence, so the overhang is whatever the primer tail
    # says and the site leaves with the stuffer. The vector is still opened
    # with ordinary enzymes, so the pair below is judged on vector geometry
    # alone: searching with an empty insert lifts exactly the one filter that
    # cannot hold (H1) and keeps every other check intact.
    route = "restriction"
    type_iis_reasons: list[str] = []
    domestication = None
    if (chosen is None and vseq and not requested_pair
            and (req.strategy or "restriction").lower() != "overlap"
            and req.allow_type_iis):
        vec_pairs, vec_facts = enzymes.rank_pairs(
            "", vseq, protected=protected, vector_len=len(vseq),
            shortlist=req.enzyme_shortlist,
            addgene_only=req.restrict_to_addgene_open,
            window=window,
            require_directional=req.directional,
            tag_frame_ok=req.want_n_terminal_tag,
            restore_budget=(req.max_restore_nt
                            if req.restore_removed_features else 0))
        # The top-scoring vector pair is not necessarily one Type IIS can
        # meet: PstI leaves a 3' overhang and NdeI leaves 2 nt, and neither
        # can be filled by a 4-nt Type IIS cut. So the pairs are tried in
        # score order and the first that a tail design actually fits is taken,
        # rather than assuming the best-scoring one works.
        _core = cds if req.keep_native_stop else cds[:-3]
        _budget = req.max_restore_nt if req.restore_removed_features else 0
        picked = False
        for cand in (p for p in vec_pairs if p.passed):
            c_up, c_dn = _restore_segments(vseq, protected, window, cand,
                                           vec_facts, _budget)
            trial, why = goldengate.design_tails(
                _core, cand.upstream, cand.downstream,
                upstream_restore=c_up, downstream_restore=c_dn,
                shortlist=req.type_iis_shortlist)
            if trial is not None:
                chosen = cand
                route = "type_iis"
                facts.update(vec_facts)
                pairs = vec_pairs
                picked = True
                progress(f"        no conventional pair survives; escalating "
                         f"to {trial.enzyme} tails on {cand.pair}")
                break
            type_iis_reasons.append(
                f"{cand.pair}: {why[0] if why else 'no Type IIS enzyme fits'}")
        # ---- rung 4: domestication -----------------------------------
        # Only reached when no Type IIS enzyme is clean on this insert. It
        # changes the DNA the user orders, so it is last and it is loud.
        if not picked and req.allow_domestication:
            for cand in (p for p in vec_pairs if p.passed):
                ov_u, ov_d, bad = goldengate.vector_end_overhangs(
                    cand.upstream, cand.downstream)
                if bad:
                    continue
                widths = {len(ov_u), len(ov_d)}
                if len(widths) != 1:
                    continue
                pool = tuple(n for n in goldengate.type_iis_enzymes()
                             if goldengate.overhang_len(n) == len(ov_u))
                dom, dom_why = domesticate.cheapest(cds, pool)
                if dom is None:
                    type_iis_reasons.extend(dom_why[:1])
                    continue
                c_up, c_dn = _restore_segments(vseq, protected, window, cand,
                                               vec_facts, _budget)
                new_core = (dom.sequence if req.keep_native_stop
                            else dom.sequence[:-3])
                trial, why = goldengate.design_tails(
                    new_core, cand.upstream, cand.downstream,
                    upstream_restore=c_up, downstream_restore=c_dn,
                    shortlist=(dom.enzyme,))
                if trial is not None:
                    cds = dom.sequence
                    domestication = dom
                    chosen = cand
                    route = "type_iis_domesticated"
                    facts.update(vec_facts)
                    pairs = vec_pairs
                    picked = True
                    progress(f"        no Type IIS enzyme is clean; "
                             f"domesticating {dom.n_changes} base(s) to use "
                             f"{dom.enzyme} on {cand.pair}")
                    break

        if not picked and not type_iis_reasons:
            type_iis_reasons.append(
                "no vector-side pair passes either, so Type IIS tails cannot "
                "help: the block is the vector, not the insert")

    # ---- rung 5: propose a vector --------------------------------------
    # Every rung above adapts the insert to a backbone that already exists.
    # When none of them can, the remaining move is to build the backbone
    # around the insert. What comes out is NOT a plasmid anyone stocks --
    # the whole thing has to be synthesised or assembled -- so this is the
    # last rung and the report says so in as many words.
    denovo_proposal = None
    if (chosen is None and vseq and vec is not None and not requested_pair
            and (req.strategy or "restriction").lower() != "overlap"
            and req.allow_denovo_vector):
        _parts = denovo.harvest(vec, source=req.vector_name)
        _props, _why = denovo.propose(_parts, cds, limit=1)
        if not _props:
            blocking.append(
                "no vector could be proposed either: "
                + (_why[0] if _why else "the donor has no usable part set"))
        else:
            _prop = _props[0]
            # Judge the proposal with the ordinary filters rather than
            # trusting it. A vector this code wrote gets no easier ride than
            # one off the shelf.
            _pairs, _facts = enzymes.rank_pairs(
                cds, _prop.sequence, protected=_prop.protected_spans(),
                vector_len=_prop.size, window=_prop.mcs_span,
                shortlist=(_prop.upstream, _prop.downstream),
                require_directional=req.directional,
                tag_frame_ok=req.want_n_terminal_tag)
            _ok = next((p for p in _pairs if p.passed), None)
            if _ok is None:
                blocking.append(
                    f"a vector was proposed ({_prop.upstream} + "
                    f"{_prop.downstream}) but it fails the same checks: "
                    + "; ".join(_pairs[0].reasons[:2] if _pairs else []))
            else:
                # From here the run is about the proposed backbone, so the
                # vector sequence, its protected parts and its insertion
                # window all change together. Leaving any of them pointing
                # at the donor would let a cut land in the origin.
                vseq = _prop.sequence
                protected = _prop.protected_spans()
                window = _prop.mcs_span
                vec = _prop.to_record(f"{req.gene_symbol}_denovo")
                pairs, facts = _pairs, _facts
                chosen = _ok
                denovo_proposal = _prop
                route = "de_novo_vector"
                # Written here rather than with the other sequences: this
                # point is reached by every de novo run, whichever assembly
                # branch it later takes.
                from Bio import SeqIO as _SeqIO
                _SeqIO.write(
                    _prop.to_record(f"{req.gene_symbol}_denovo_vector"),
                    str(out / "sequences" / "proposed_vector.gb"), "genbank")
                package.write_fasta(
                    out / "sequences" / "proposed_vector.fasta",
                    f"proposed_backbone_{_prop.upstream}_{_prop.downstream}",
                    _prop.sequence)
                progress(f"        no existing backbone fits; proposing a "
                         f"{_prop.size:,} bp vector opened with "
                         f"{_prop.upstream} + {_prop.downstream}")

    if chosen is not None and not chosen.passed:
        blocking.append(
            f"the selected pair {chosen.pair} fails a mandatory check: "
            + "; ".join(chosen.reasons))

    displayed = list(enumerate(pairs[:20], 1))
    if chosen is not None and all(p is not chosen for _, p in displayed):
        chosen_rank = pairs.index(chosen) + 1
        displayed.append((chosen_rank, chosen))

    enzyme_pair_rows = [{
        "rank": rank, "pair": p.pair, "score": p.score,
        "verdict": "accepted" if p.passed else "REJECTED",
        "requested": "yes" if requested_pair and p.pair == requested_pair else "no",
        "excised_bp": (p.excised[1] - p.excised[0] + 1) if p.excised else "",
        "features_removed": ", ".join(p.damaged_features) or "none",
        "reason": "; ".join(p.reasons) or "passes every hard filter",
    } for rank, p in displayed]

    enzyme_fact_rows = [{
        "enzyme": f.name, "recognition": f.site, "cut": f.elucidation,
        "overhang": f.overhang or "blunt",
        "end": "5'" if f.is_five_prime else ("blunt" if f.is_blunt else "3'"),
        "sites_in_insert": len(f.insert_sites),
        "sites_in_vector": len(f.vector_sites),
        "suppliers": f.suppliers,
        "addgene_open": f.addgene_id or "—",
        "methylation_sensitive": "yes" if f.methylation_sensitive else "no",
    } for f in sorted(facts.values(), key=lambda x: x.name)
        if f.unique_in_vector or not f.insert_sites][:40]

    # ---- 4. primers ------------------------------------------------------
    progress("  [4/8] designing primers")
    is_overlap = (req.strategy or "restriction").lower() == "overlap"
    ins_pt = req.insertion_point
    res_at = req.resume_at
    if is_overlap and vseq:
        if ins_pt is None:
            # If the cassette already holds an insert, replace exactly that.
            # Overlap assembly does not cut with enzymes, so the boundaries of
            # a restriction pair are the wrong guide here: following them would
            # excise the vector context either side of the insert as well, and
            # that context is kept when the arms land on the insert itself.
            existing_ins = [
                (s, e) for _, s, e, cls in protected
                if cls == "insert" and (not window or (window[0] <= s and e <= window[1]))
            ]
            if existing_ins:
                s0, e0 = existing_ins[0]
                ins_pt = s0 - 1
                res_at = res_at or (e0 + 1)
            elif chosen and chosen.passed:
                ins_pt = assemble.cut_position(chosen.upstream, vseq) - 1
                res_at = res_at or assemble.cut_position(chosen.downstream, vseq)
            else:
                orf0_guess = _orf_start(vseq)
                ins_pt = (orf0_guess + 2) if orf0_guess else (window[0] if window else 1)
                res_at = res_at or (ins_pt + 1)
        elif res_at is None:
            res_at = ins_pt + 1

    up_site = facts[chosen.upstream].site if chosen and chosen.upstream in facts else ""
    dn_site = facts[chosen.downstream].site if chosen and chosen.downstream in facts else ""
    if not is_overlap and chosen:
        up_leader, up_ldr_warn = enzymes.choose_leader(
            chosen.upstream, req.leader_bases, up_site)
        dn_leader, dn_ldr_warn = enzymes.choose_leader(
            chosen.downstream, req.leader_bases,
            str(Seq(dn_site).reverse_complement()) if dn_site else "")
    else:
        raw_ldr = req.leader_bases if req.leader_bases and req.leader_bases.lower() != "auto" else "ACGACT"
        up_leader, dn_leader = raw_ldr.upper(), raw_ldr.upper()
        up_ldr_warn, dn_ldr_warn = [], []

    up_restore, dn_restore = ("", "")
    if not is_overlap:
        up_restore, dn_restore = _restore_segments(
            vseq, protected, window, chosen, facts,
            req.max_restore_nt if req.restore_removed_features else 0)

    fwd = primers.design_candidates(cds, direction="forward",
                                    n=req.primer_candidates)
    rev = primers.design_candidates(cds, direction="reverse",
                                    n=req.primer_candidates,
                                    keep_stop=req.keep_native_stop)

    insert_seq = cds if req.keep_native_stop else cds[:-3]

    # The Type IIS tails are designed once the rebuilt context is known, so
    # the enzyme is chosen against the sequence the amplicon will actually
    # carry -- core plus restored vector context -- not against the bare CDS.
    iis_plan = None
    # startswith, not ==: rung 4 sets "type_iis_domesticated", and an exact
    # comparison here silently skipped the whole Type IIS branch, leaving no
    # plan, no amplicon and no construct -- with an empty check table that
    # read as "nothing failed".
    if route.startswith("type_iis") and chosen is not None:
        iis_plan, why = goldengate.design_tails(
            insert_seq, chosen.upstream, chosen.downstream,
            upstream_restore=up_restore, downstream_restore=dn_restore,
            shortlist=((domestication.enzyme,) if domestication is not None
                       else req.type_iis_shortlist))
        if iis_plan is None:
            type_iis_reasons.extend(why[:3])
            if domestication is None:
                route = "restriction"
                blocking.append(
                    "no Type IIS enzyme fits this insert and vector digest: "
                    + "; ".join(why[:2]))
            else:
                # The insert has already been altered. Falling back quietly
                # would ship changed DNA under a route that never asked for
                # it, so this is stated as blocking instead.
                blocking.append(
                    f"the insert was domesticated for "
                    f"{domestication.enzyme} but the tail design then failed "
                    f"({why[0] if why else 'no reason given'}); do not order "
                    f"this sequence")

    overlap_design = None
    if is_overlap and vseq and ins_pt:
        hom = req.homology_length
        nvec = len(vseq)
        up_arm = (vseq + vseq)[nvec + ins_pt - hom:nvec + ins_pt]
        dn_arm = (vseq + vseq)[res_at - 1:res_at - 1 + hom]
        rev_tail = str(Seq(dn_arm).reverse_complement())
        for p in fwd:
            primers.add_cloning_tail(p, site="", leader=up_arm)
        for p in rev:
            primers.add_cloning_tail(p, site="", leader=rev_tail)
        from engines.assembly import overlap_primer_design as opd
        overlap_design = opd.design(
            req.overlap_engine, insert_seq, up_arm, dn_arm, hom)
    elif iis_plan is not None:
        # The tail body is the Type IIS site, its spacer and the overhang the
        # vector digest presents. Both primers carry it in the orientation
        # they are ordered in: the reverse primer IS the bottom strand, so its
        # overhang is written as-is, not reverse-complemented.
        site_f = (iis_plan.enzyme_site + iis_plan.spacer
                  + iis_plan.upstream_overhang)
        site_r = (iis_plan.enzyme_site + iis_plan.spacer
                  + iis_plan.downstream_overhang)
        for p in fwd:
            primers.add_cloning_tail(p, site=site_f, leader=iis_plan.leader,
                                     restore=up_restore)
        for p in rev:
            primers.add_cloning_tail(
                p, site=site_r, leader=iis_plan.leader,
                restore=str(Seq(dn_restore).reverse_complement())
                if dn_restore else "")
    else:
        for p in fwd:
            primers.add_cloning_tail(p, site=up_site, leader=up_leader,
                                     restore=up_restore)
            p.warnings.extend(w for w in up_ldr_warn if w not in p.warnings)
        for p in rev:
            primers.add_cloning_tail(
                p,
                site=str(Seq(dn_site).reverse_complement()) if dn_site else "",
                leader=dn_leader,
                restore=str(Seq(dn_restore).reverse_complement())
                if dn_restore else "")
            p.warnings.extend(w for w in dn_ldr_warn if w not in p.warnings)

    primer_rows = [p.row() for p in fwd + rev]
    core = len(cds) if req.keep_native_stop else len(cds) - 3
    pair_rows = primers.pair_report(fwd, rev, core)

    # ---- 5. assembly -----------------------------------------------------
    progress("  [5/8] assembling the construct")
    construct = None
    check_rows: list[dict] = []
    if is_overlap and vseq and ins_pt:
        try:
            amplicon = fwd[0].tail + insert_seq + str(Seq(rev[0].tail).reverse_complement())
            package.write_fasta(
                out / "sequences" / "tailed_amplicon.fasta",
                f"{req.gene_symbol}_amplicon_with_homology_tails", amplicon)
            construct = assemble.build_overlap(
                vector=vseq, insert=insert_seq, insertion_point=ins_pt,
                resume_at=res_at, engine=req.overlap_engine,
                name=f"{req.vector_name}-{req.gene_symbol}")
            lead = _leader_peptide(vseq, ins_pt + 1)
            down = _downstream_peptide(vseq, res_at)
            assemble.validate(construct, insert=insert_seq, vector=vseq,
                              expect_n_tag=req.want_n_terminal_tag,
                              expect_c_tag=req.want_c_terminal_tag,
                              tag_leader_peptide=lead,
                              downstream_peptide=down,
                              orf_start=(
                                  construct.insert_start
                                  + _upstream_remainder(chosen.upstream)
                                  if denovo_proposal is not None
                                  else _orf_start(vseq)),
                              insert_peptide=str(Seq(
                                  insert_seq[:len(insert_seq) // 3 * 3]
                              ).translate()).rstrip("*"),
                              leading_noncoding=(
                                  _upstream_remainder(chosen.upstream)
                                  if denovo_proposal is not None else 0),
                              trailing_noncoding=(
                                  _downstream_remainder(chosen.downstream)
                                  if denovo_proposal is not None else 0))
            if overlap_design:
                for chk in overlap_design.checks:
                    construct.add(f"overlap: {chk.name}", chk.status, chk.detail)
            if replaced_insert_seq and replaced_insert_span:
                still_present = (replaced_insert_seq in construct.sequence)
                construct.add(
                    "prior insert removed",
                    "FAIL" if still_present else "PASS",
                    f"prior insert {replaced_insert_span[0]:,}–{replaced_insert_span[1]:,} "
                    f"({len(replaced_insert_seq):,} bp) is "
                    + ("STILL PRESENT in final construct" if still_present
                       else "absent from final construct"))
            check_rows = [{"check": a, "result": b, "detail": c}
                          for a, b, c in construct.checks]
            package.write_fasta(
                out / "sequences" / "recombinant_plasmid.fasta",
                construct.name, construct.sequence)
        except ValueError as exc:
            blocking.append(f"assembly not attempted: {exc}")
    elif vseq and chosen and chosen.excised:
        try:
            if iis_plan is not None:
                # Already validated in goldengate: the amplicon carries
                # exactly two sites and the released fragment presents the
                # overhangs this vector digest leaves.
                fragment, amplicon = (iis_plan.insert_fragment,
                                      iis_plan.amplicon)
            else:
                fragment, amplicon = assemble.prepare_insert_fragment(
                    insert_seq, chosen.upstream, chosen.downstream,
                    up_leader, downstream_leader=dn_leader,
                    upstream_restore=up_restore,
                    downstream_restore=dn_restore)
            package.write_fasta(
                out / "sequences" / "tailed_amplicon.fasta",
                f"{req.gene_symbol}_amplicon_with_cloning_tails", amplicon)
            construct = assemble.build(
                vector=vseq, insert=fragment,
                upstream=chosen.upstream, downstream=chosen.downstream,
                name=f"{req.vector_name}-{req.gene_symbol}")
            lead = _leader_peptide(vseq, assemble.cut_position(
                chosen.upstream, vseq))
            down = _downstream_peptide(vseq, assemble.cut_position(
                chosen.downstream, vseq))
            # The fragment ends with rebuilt vector context plus the part of
            # the downstream site that ligation regenerates; neither is coding.
            from Bio.Restriction import Restriction as _R
            _dn_enz = getattr(_R, chosen.downstream, None)
            _up_enz = getattr(_R, chosen.upstream, None)
            if iis_plan is not None:
                # The fragment carries the overhang, whatever part of the
                # upstream site the vector cannot supply, and the rebuilt
                # context -- all of it non-coding and all of it ahead of the
                # start codon.
                leading = iis_plan.leading_noncoding + len(up_restore)
                trailing = (len(dn_restore)
                            + len(iis_plan.downstream_site_remainder))
            else:
                trailing = len(dn_restore) + ((getattr(_dn_enz, "fst5", 0) or 0)
                                              if dn_restore else 0)
                leading = len(up_restore) + ((len(up_site)
                                              - (getattr(_up_enz, "fst5", 0) or 0))
                                             if up_restore else 0)
            assemble.validate(construct, insert=fragment, vector=vseq,
                              expect_n_tag=req.want_n_terminal_tag,
                              expect_c_tag=req.want_c_terminal_tag,
                              tag_leader_peptide=lead,
                              downstream_peptide=down,
                              # A proposed backbone has no start codon: the
                              # insert brings its own, so the frame begins at
                              # the insert's ATG inside the construct.
                              orf_start=(
                                  construct.insert_start + leading
                                  + _upstream_remainder(chosen.upstream)
                                  if denovo_proposal is not None
                                  else _orf_start(vseq)),
                              insert_peptide=str(Seq(
                                  insert_seq[:len(insert_seq)//3*3]
                              ).translate()).rstrip("*"),
                              leading_noncoding=(
                                  leading + _upstream_remainder(chosen.upstream)
                                  if denovo_proposal is not None else leading),
                              trailing_noncoding=(
                                  trailing
                                  + _downstream_remainder(chosen.downstream)
                                  if denovo_proposal is not None
                                  else trailing))
            # Rebuilding context changes what the primer is, so it is stated
            # as a check rather than done quietly: the reader has to know the
            # tail carries vector sequence, not just a site.
            if up_restore or dn_restore:
                names = ", ".join(chosen.restored_features) or "vector context"
                parts = []
                if up_restore:
                    parts.append(f"{len(up_restore)} nt on the forward tail")
                if dn_restore:
                    parts.append(f"{len(dn_restore)} nt on the reverse tail")
                construct.add(
                    "vector context rebuilt on the primer tails",
                    "FLAG",
                    f"the digest removes {names}; restored verbatim as "
                    + " and ".join(parts)
                    + ". Verify the rebuilt span against the parent vector "
                      "before ordering.")

            # Escalating changes what the user orders and how they digest, so
            # it is stated plainly rather than folded into the primer table.
            if iis_plan is not None:
                alts = ", ".join(iis_plan.alternatives)
                construct.add(
                    f"route: Type IIS tails ({iis_plan.enzyme})",
                    "FLAG",
                    f"no conventional pair is absent from this insert, so the "
                    f"overhangs are built by PCR instead of found: amplify "
                    f"with the {iis_plan.enzyme} tails, digest the amplicon "
                    f"with {iis_plan.enzyme} alone, and open the vector with "
                    f"{chosen.upstream} + {chosen.downstream} as usual. The "
                    f"two digests are separate, so {iis_plan.enzyme} sites in "
                    f"the vector do not matter. "
                    + (f"Interchangeable: {alts}. " if alts else "")
                    + f"The {iis_plan.enzyme} sites leave with the stuffer, "
                      f"so both junctions are scarless.")
                for nm, ov, enz in (("5'", iis_plan.upstream_overhang,
                                     chosen.upstream),
                                    ("3'", iis_plan.downstream_overhang,
                                     chosen.downstream)):
                    construct.add(
                        f"{nm} overhang matches {enz}",
                        "PASS" if ov == str(getattr(R, enz).ovhgseq) else "FAIL",
                        f"tail presents {ov}; {enz} leaves "
                        f"{getattr(R, enz).ovhgseq}")

            # Domestication changed the DNA the user will order. That is a
            # different experiment -- usually gene synthesis rather than a
            # PCR off cDNA -- so it is stated as a FLAG, never folded in
            # quietly.
            if domestication is not None:
                construct.add(
                    f"insert domesticated to remove {domestication.enzyme} "
                    f"site(s)",
                    "FLAG",
                    domestication.summary()
                    + f" Original site(s) at {domestication.sites_removed}. "
                      f"Check the changed codons against your template "
                      f"before ordering.")

            # A proposed backbone does not exist yet. Saying only "route:
            # de novo" would let that pass as a routine choice, when it is
            # the difference between buying a plasmid and ordering 2.7 kb of
            # synthetic DNA.
            if denovo_proposal is not None:
                construct.add(
                    "vector proposed, not obtained",
                    "FLAG",
                    denovo_proposal.summary()
                    + " This plasmid does not exist: the backbone must be "
                      "synthesised or assembled from its parts before any "
                      "cloning is possible. Every part is a real sequence "
                      "taken from the donor you supplied, but the "
                      "arrangement is untested. Verify it by sequencing."
                    + " The proposal carries no affinity tag: the insert's"
                      " own ATG is the start codon, so expression is"
                      " untagged and the tag checks below fail by design,"
                      " not by accident. Add a tag part to the donor if you"
                      " need one."
                    + (" " + "; ".join(denovo_proposal.notes)
                       if denovo_proposal.notes else ""))

            # How to tell a correct clone from religated parent before
            # paying for sequencing. Reported as bands a gel actually
            # resolves, not as raw fragment counts.
            diag = digest.choose_diagnostic(construct.sequence, vseq, limit=3)
            construct.add(
                "diagnostic digest for colony screening",
                "PASS" if diag else "FLAG",
                "; ".join(d.summary() for d in diag) if diag
                else ("no single enzyme separates the clone from the parent "
                      "on a gel; screen by colony PCR across a junction "
                      "instead"))

            # Dam/Dcm methylation. Only the VECTOR digest is affected: the
            # insert arrives as a PCR product, and polymerases do not
            # methylate, so amplicon sites are cuttable whatever their
            # context. A blocked vector site makes an otherwise perfect
            # design fail at the bench, which is why it is a check and not a
            # footnote.
            meth = methylation.blocked_in(vseq, chosen.upstream,
                                          chosen.downstream)
            construct.add(
                "Dam/Dcm methylation of the vector sites",
                "FLAG" if meth else "PASS",
                "; ".join(h.advice() for h in meth) if meth
                else (f"neither {chosen.upstream} nor {chosen.downstream} "
                      f"overlaps GATC or CCWGG at the sites used, so a "
                      f"plasmid from a standard dam+/dcm+ strain cuts "
                      f"normally"))

            f_min, f_note = enzymes.min_flanking_bases(chosen.upstream)
            r_min, r_note = enzymes.min_flanking_bases(chosen.downstream)
            construct.add(
                f"5' flanking leader ({chosen.upstream})",
                "FLAG" if up_ldr_warn else "PASS",
                "; ".join(up_ldr_warn) if up_ldr_warn
                else f"'{up_leader}' ({len(up_leader)} nt >= {f_min} nt min; {f_note})")
            construct.add(
                f"5' flanking leader ({chosen.downstream})",
                "FLAG" if dn_ldr_warn else "PASS",
                "; ".join(dn_ldr_warn) if dn_ldr_warn
                else f"'{dn_leader}' ({len(dn_leader)} nt >= {r_min} nt min; {r_note})")
            check_rows = [{"check": a, "result": b, "detail": c}
                          for a, b, c in construct.checks]
            package.write_fasta(
                out / "sequences" / "recombinant_plasmid.fasta",
                construct.name, construct.sequence)
        except ValueError as exc:
            blocking.append(f"assembly not attempted: {exc}")

    # ---- 6. figures -------------------------------------------------------
    progress("  [6/8] drawing figures")
    fdir = out / "figures"
    srcnote = f"Computed by {SOFTWARE} from {rec.id}" + (
        f" and {vec.id}" if vec else "")

    # Enzymes with the fewest sites are the informative ones: a near-miss
    # tells the reader something, a 200-cutter does not.
    cutters = dict(sorted(((n, f.insert_sites) for n, f in facts.items()
                           if f.insert_sites),
                          key=lambda kv: (len(kv[1]), kv[0]))[:10])
    clean = sorted(n for n, f in facts.items() if not f.insert_sites)
    n = nextfig()
    figs["insert_map"] = figures.insert_restriction_map(
        fdir, "fig_insert_restriction_map", length=len(cds),
        cutters=cutters, non_cutters=clean,
        number=n, title=f"Restriction map of the {req.gene_symbol} CDS",
        subtitle=f"{len(cds):,} bp · enzymes screened: {len(facts)}",
        note=srcnote)[0]
    captions["insert_map"] = (
        f"{n}. Restriction sites within the {req.gene_symbol} coding "
        f"sequence. Enzymes listed below the axis have no site and remain "
        f"usable for this design.")

    n = nextfig()
    figs["primer_map"] = figures.primer_map(
        fdir, "fig_primer_map", core_len=core,
        forwards=[{"name": p.name, "anneal_len": p.anneal_length,
                   "tail_len": len(p.tail), "tm": p.tm} for p in fwd],
        reverses=[{"name": p.name, "anneal_len": p.anneal_length,
                   "tail_len": len(p.tail), "tm": p.tm} for p in rev],
        number=n, title="Primer placement at the insert termini",
        subtitle=primers.TM_NOTE, note=srcnote)[0]
    captions["primer_map"] = (
        f"{n}. Annealing footprints and 5' cloning tails at base resolution. "
        f"All candidates are anchored at the coding sequence's ends and "
        f"differ only in how far they reach inward; the tails are not "
        f"templated and do not anneal in the first cycle.")

    if pairs:
        chart_rows = [{
            "rank": i + 1,
            "pair": p.pair,
            "score": p.score,
            "passed": p.passed,
            "reason": (p.reasons[0] if p.reasons else ""),
            "requested": bool(requested_pair and p.pair == requested_pair),
            "out_of_sequence": False,
        } for i, p in enumerate(pairs[:12])]
        if chosen is not None and all(p is not chosen for p in pairs[:12]):
            chart_rows.append({
                "rank": pairs.index(chosen) + 1,
                "pair": chosen.pair,
                "score": chosen.score,
                "passed": chosen.passed,
                "reason": (chosen.reasons[0] if chosen.reasons else ""),
                "requested": True,
                "out_of_sequence": True,
            })
        n = nextfig()
        figs["enzyme_scores"] = figures.enzyme_score_chart(
            fdir, "fig_enzyme_scores",
            rows=chart_rows,
            number=n, title="Ranked enzyme pairs",
            subtitle="Hard filters applied before ranking; "
                     "a rejected pair is never recommended",
            note=srcnote)[0]
        captions["enzyme_scores"] = (
            f"{n}. Weighted suitability score for each enzyme pair. Grey bars "
            f"failed a mandatory filter and are shown for transparency only.")

    if vec:
        vfeats = figures.features_from_record(vec)
        vsites = [Site(nm, facts[nm].vector_sites[0])
                  for nm in ({chosen.upstream, chosen.downstream}
                             if chosen else set())
                  if nm in facts and facts[nm].vector_sites]
        n = nextfig()
        figs["vector_before"] = figures.circular_plasmid_map(
            fdir, "fig_vector_before", name=req.vector_name,
            length=len(vseq), features=vfeats, sites=vsites, number=n,
            title="Starting vector, annotated",
            subtitle=f"{vec.id} · {len(vseq):,} bp · circular",
            note=f"Source: {vec.id}")[0]
        captions["vector_before"] = (
            f"{n}. The starting vector before cloning, with the selected "
            f"restriction sites marked.")

        if construct:
            cfeats = [f for f in vfeats
                      if f.end < construct.excised[0]
                      or f.start > construct.excised[1]]
            shift = len(insert_seq) - construct.excised_len
            for f in cfeats:
                if f.start > construct.excised[1]:
                    f.start += shift
                    f.end += shift
            cfeats.append(Feat(req.gene_symbol, construct.insert_start,
                               construct.insert_end, 1, "insert"))
            csites = []
            if not is_overlap and chosen:
                for nm in {chosen.upstream, chosen.downstream}:
                    hits = getattr(R, nm).search(Seq(construct.sequence),
                                                 linear=False)
                    csites.extend(Site(nm, h) for h in hits)
            n = nextfig()
            figs["vector_after"] = figures.circular_plasmid_map(
                fdir, "fig_recombinant", name=construct.name,
                length=construct.length, features=cfeats, sites=csites,
                number=n, title="Recombinant plasmid",
                subtitle=f"{construct.length:,} bp · "
                         f"{req.gene_symbol} inserted at "
                         f"{construct.insert_start:,}–"
                         f"{construct.insert_end:,}",
                note=srcnote)[0]
            captions["vector_after"] = (
                f"{n}. The recombinant plasmid. The {construct.excised_len:,} "
                f"bp fragment between the two sites is replaced by the "
                f"{len(insert_seq):,} bp insert.")

            # cassette -- every window below is codon aligned to the
            # construct's own reading frame, so the peptides shown are the
            # ones that will actually be made.
            orf0 = _orf_start(vseq)
            cseq = construct.sequence

            def codon_window(center: int, before: int, after: int) -> str:
                """`before`/`after` codons around `center`, frame-aligned."""
                off = (center - orf0) % 3
                a = center - off - 3 * before
                b = center - off + 3 * after
                return cseq[max(0, a - 1):b - 1]

            def row(caption: str, dna: str) -> tuple[str, str, str]:
                return (caption, dna,
                        str(Seq(dna[:len(dna) // 3 * 3]).translate()))

            lead_dna = cseq[orf0 - 1:construct.insert_start - 1]
            tail_dna = codon_window(construct.insert_end + 1, 0, 14)
            up_lbl = f"{req.overlap_engine} 5' junction" if is_overlap else f"{chosen.upstream} site"
            dn_lbl = f"{req.overlap_engine} 3' junction" if is_overlap else f"{chosen.downstream} site"
            n = nextfig()
            figs["cassette"] = figures.cassette_map(
                fdir, "fig_cassette",
                segments=[("vector leader", lead_dna, "tag"),
                          (req.gene_symbol, insert_seq, "insert"),
                          ("vector 3' extension", tail_dna, "tag")],
                peptide_rows=[
                    row(f"5' junction -- {up_lbl}, "
                        f"start codon and tag leader into the insert",
                        codon_window(construct.insert_start, 7, 7)),
                    row(f"insert, first 15 codons",
                        codon_window(construct.insert_start, 0, 15)),
                    row(f"3' junction -- insert reading into the "
                        f"{dn_lbl} and C-terminal tag",
                        codon_window(construct.insert_end + 1, 7, 9)),
                ],
                number=n, title="Expression cassette and reading frame",
                subtitle="Vector leader, insert and vector 3' extension, "
                         "translated in the construct frame",
                note=srcnote)[0]
            captions["cassette"] = (
                f"{n}. Reading-frame context across both junctions. Each "
                f"amino acid sits beneath its own codon.")

    # ---- 7. tables and text ----------------------------------------------
    progress("  [7/8] writing tables and the report")
    tdir = out / "tables"
    package.write_csv(tdir / "gene_identification.csv", gene_table)
    package.write_csv(tdir / "expression_feasibility.csv", expression_rows)
    package.write_csv(tdir / "primer_candidates.csv", primer_rows)
    package.write_csv(tdir / "primer_pairs.csv", pair_rows)
    package.write_csv(tdir / "enzyme_pairs_ranked.csv", enzyme_pair_rows)
    package.write_csv(tdir / "enzyme_properties.csv", enzyme_fact_rows)
    package.write_csv(tdir / "construct_validation.csv", check_rows)
    package.write_csv(tdir / "provenance.csv", provenance_rows)

    vector_feature_rows = [
        {"feature": f.name, "class": f.cls, "start": f.start, "end": f.end,
         "length_bp": f.length,
         "strand": "+" if f.strand > 0 else "-"}
        for f in (figures.features_from_record(vec) if vec else [])]
    package.write_csv(tdir / "vector_features.csv", vector_feature_rows)

    final_primer_rows = [
        {"name": p.name, "full_sequence": p.full, "total_length": p.length,
         "tm": round(p.tm, 1), "gc": round(p.gc, 1)}
        for p in fwd + rev]

    ctx = {
        "software": SOFTWARE,
        "request": asdict(req),
        "blocking": blocking,
        "figures": figs,
        "captions": captions,
        "tables": {
            "gene": gene_table,
            "expression": expression_rows,
            "primers": primer_rows,
            "final_primers": final_primer_rows,
            "primer_pairs": pair_rows[:10],
            "enzyme_pairs": enzyme_pair_rows,
            "enzyme_facts": enzyme_fact_rows[:25],
            "vector_features": vector_feature_rows,
            "construct_checks": check_rows,
            "provenance": provenance_rows,
        },
        "text": {
            **_narrative(req, rec, organism, cds, span, protein,
                         ref_protein, chosen, construct, vec,
                         blocking),
            "expression_notes": expr_report.notes,
        },
    }
    # The report's context is about presentation; the run's outcome lives in
    # the returned dict. The agent prompt needs the outcome -- above all which
    # checks failed -- so those facts are folded in here rather than
    # described twice.
    ctx.update({
        "resolved_accession": resolved_accession,
        "gene_candidates": gene_candidates,
        "route": route,
        "chosen_pair": chosen.pair if chosen is not None else None,
        "construct_len": construct.length if construct is not None else None,
        "type_iis_enzyme": (iis_plan.enzyme if iis_plan is not None else None),
        "type_iis_alternatives": (list(iis_plan.alternatives)
                                  if iis_plan is not None else []),
        "domesticated": domestication is not None,
        "domestication_enzyme": (domestication.enzyme if domestication
                                 else None),
        "domestication_changes": ([
            {"codon": c.codon_index, "from": c.codon_was, "to": c.codon_now}
            for c in domestication.changes] if domestication else []),
        "domestication_needs_synthesis": (
            (not domestication.primer_reachable) if domestication else False),
        "denovo_vector": denovo_proposal is not None,
        "denovo_vector_size": (denovo_proposal.size if denovo_proposal
                               else None),
        "denovo_vector_pair": (
            f"{denovo_proposal.upstream} + {denovo_proposal.downstream}"
            if denovo_proposal else None),
    })
    # Written before the prompt is built, so the prompt's file list reflects
    # what is actually on disk rather than what will be there a moment later.
    package.write_json(out / "analysis" / "run_context.json",
                       {k: v for k, v in ctx.items()
                        if k not in ("figures", "agent_prompt")})

    ctx["agent_prompt"] = agent_prompt.build(ctx, out)
    prompt_path = agent_prompt.write(ctx, out)

    report_path = report.build_report(
        ctx, out / f"{req.project_name}_report.docx")
    req.to_json(out / "input" / "request.json")
    package.write_csv(out / "MANIFEST.csv", package.manifest(out))

    # ---- 8. zip -----------------------------------------------------------
    progress("  [8/8] packaging")
    zip_path = Path(req.outdir) / f"{req.project_name}.zip"
    package.make_zip(out, zip_path)

    return {"outdir": out, "zip": zip_path, "report": report_path,
            "figures": figs, "blocking": blocking,
            "strategy": "overlap" if is_overlap else "restriction",
            "route": "overlap" if is_overlap else route,
            "type_iis_enzyme": iis_plan.enzyme if iis_plan else None,
            "type_iis_alternatives": (list(iis_plan.alternatives)
                                      if iis_plan else []),
            "type_iis_overhangs": ([iis_plan.upstream_overhang,
                                    iis_plan.downstream_overhang]
                                   if iis_plan else []),
            "type_iis_reasons": type_iis_reasons,
            "domesticated": domestication is not None,
            "domestication_enzyme": (domestication.enzyme if domestication
                                     else None),
            "domestication_changes": ([
                {"position": c.position, "codon": c.codon_index,
                 "from": c.codon_was, "to": c.codon_now, "residue": c.residue}
                for c in domestication.changes] if domestication else []),
            "resolved_accession": resolved_accession,
            "gene_candidates": gene_candidates,
            "agent_prompt_path": str(prompt_path),
            "denovo_vector": denovo_proposal is not None,
            "denovo_vector_size": (denovo_proposal.size if denovo_proposal
                                   else None),
            "denovo_vector_pair": (
                f"{denovo_proposal.upstream} + {denovo_proposal.downstream}"
                if denovo_proposal else None),
            "denovo_vector_parts": ([
                {"label": l, "start": a, "end": b, "role": r}
                for l, a, b, r in denovo_proposal.spans]
                if denovo_proposal else []),
            "domestication_needs_synthesis": (
                (not domestication.primer_reachable) if domestication
                else False),
            "chosen_pair": (f"overlap:{req.overlap_engine}" if is_overlap
                            else (chosen.pair if chosen else None)),
            "chosen_passed": (True if is_overlap and construct and not construct.failed
                              else bool(chosen and chosen.passed)),
            "expression_verdict": expr_report.verdict,
            "construct_len": construct.length if construct else None,
            "failed_checks": [c[0] for c in construct.failed] if construct
            else []}


# --------------------------------------------------------------------------

def _narrative(req, rec, organism, cds, span, protein, ref_protein, chosen,
               construct, vec, blocking) -> dict:
    gene = (
        f"The {req.gene_symbol} coding sequence was retrieved from "
        f"{rec.id} ({organism}). The annotated CDS spans {span[0]}..{span[1]} "
        f"on the transcript, giving {len(cds):,} bp and {len(cds)//3} codons. "
        + ("The computed translation is identical to the protein recorded on "
           "the same entry, confirming the extracted reading frame."
           if ref_protein and protein.rstrip('*') == ref_protein else
           "No reference translation was available on the record for "
           "comparison.")
    )
    insert = (
        f"The insert is the {req.gene_symbol} CDS"
        + ("" if req.keep_native_stop else
           " with the native stop codon removed, so that translation reads "
           "through into the vector's downstream coding sequence")
        + f", {len(cds) - (0 if req.keep_native_stop else 3):,} bp."
    )
    primer_method = (
        "Cloning primers must anneal at the CDS termini, so candidates were "
        "enumerated by varying the annealing length at a fixed anchor rather "
        "than by unconstrained design, which drifts inward and would amplify "
        "a truncated insert. Each candidate was then scored with Primer3's "
        f"thermodynamic calculators ({primers.TM_NOTE}). Penalties for "
        "melting-temperature deviation, GC content, hairpin and self-dimer "
        "stability, 3' end composition and base runs are listed per primer."
    )
    enz = (
        "Enzymes were screened against the insert and the complete vector. "
        "Hard filters are applied before any ranking: an enzyme that cuts the "
        "insert, that does not cut the vector exactly once, whose ends are "
        "compatible with its partner's, or whose digest would remove a "
        "protected vector feature, is rejected outright and can never be "
        "recommended regardless of its score."
    )
    if req.forward_enzyme and req.reverse_enzyme and chosen:
        verdict_word = "accepted" if chosen.passed else "rejected"
        enz += (f" The requested pair {chosen.pair} (score {chosen.score:.1f}) "
                f"was {verdict_word}.")
    if chosen and chosen.damaged_features:
        enz += (" The selected pair removes " +
                ", ".join(chosen.damaged_features) +
                ", which is why it fails the protected-feature filter.")
    is_overlap = (req.strategy or "restriction").lower() == "overlap"
    if is_overlap:
        approach = (
            f"The insert is joined into {req.vector_name} by "
            f"{req.overlap_engine.upper()} overlap-based assembly using "
            f"{req.homology_length} nt vector-homology tails.")
    else:
        approach = (
            f"The insert is placed between the {chosen.upstream} and "
            f"{chosen.downstream} sites of {req.vector_name}. "
            if chosen else
            "No enzyme pair satisfied every mandatory filter. ")
    if construct:
        approach += (
            f"The {construct.excised_len:,} bp fragment between the two "
            f"{'junctions' if is_overlap else 'cuts'} "
            f"is removed and replaced by the insert, giving a "
            f"{construct.length:,} bp recombinant plasmid."
            + ("" if is_overlap else
               " Because the two enzymes leave incompatible ends, the insert "
               "can ligate in only one orientation."))
    if is_overlap:
        construction = (
            "Proposed, not performed. The coding sequence is amplified with a "
            "high-fidelity polymerase using primers carrying vector-homology "
            "tails. The vector is linearized at the insertion junction, "
            "DpnI-treated if PCR-linearized, and the purified insert and vector "
            f"are joined via {req.overlap_engine.upper()} assembly."
        )
    else:
        construction = (
            "Proposed, not performed. The coding sequence is amplified from a "
            "suitable template with the designed primers and a high-fidelity "
            "polymerase. The amplicon and the vector are digested with the "
            "selected enzymes, the digested vector is dephosphorylated to "
            "suppress self-ligation, both fragments are purified, and the insert "
            "is ligated into the prepared backbone with T4 DNA ligase."
        )
    amplification = (
        f"Proposed, not performed. The ligation is transformed into "
        f"{req.cloning_host} for propagation, selecting on the antibiotic "
        f"matching the vector's annotated resistance marker — this must be "
        f"read from the vector record rather than assumed. Candidate colonies "
        f"are screened before plasmid preparation, and the verified construct "
        f"is then transformed into {req.expression_host} for expression."
    )
    verification = (
        "The construct should be confirmed by diagnostic restriction digest, "
        "by colony PCR across the insert, and by Sanger sequencing reading "
        "both junctions and the full insert. This tool deliberately makes no "
        "prediction of the outcome of any of these experiments."
    )
    limitations = [
        "Every result is computational. The tool models the design and not "
        "the experiment, and makes no prediction of experimental outcomes by "
        "design.",
        "Restriction-site analysis uses the Biopython/REBASE catalogue, which "
        "is not guaranteed identical to any supplier's current database.",
        "5' flanking leader lengths are checked against a curated vendor "
        "cleavage-near-end table (with a conservative 6 nt fallback for "
        "unlisted enzymes); confirm exact reaction conditions against "
        "supplier data.",
        "Double-digest buffer compatibility and star activity are not "
        "modelled; confirm reaction conditions against supplier data.",
        "Primer specificity was not checked against a genome or transcriptome; "
        "a BLAST specificity check should be run before ordering.",
    ]
    for b in blocking:
        limitations.append("Unresolved: " + b)
    refs = [
        f"National Center for Biotechnology Information. Nucleotide record "
        f"{rec.id}. https://www.ncbi.nlm.nih.gov/nuccore/{rec.id}",
        "Cock PJA et al. Biopython: freely available Python tools for "
        "computational molecular biology and bioinformatics. Bioinformatics "
        "25(11):1422–1423, 2009.",
        "Untergasser A et al. Primer3 — new capabilities and interfaces. "
        "Nucleic Acids Research 40(15):e115, 2012.",
        "Roberts RJ et al. REBASE — a database for DNA restriction and "
        "modification. Nucleic Acids Research 51:D629–D630, 2023.",
    ]
    if vec:
        refs.insert(1, f"Vector sequence record {vec.id}.")
    return {"gene": gene, "insert": insert, "primer_method": primer_method,
            "enzymes": enz, "formula": enzymes.formula_text(),
            "approach": approach, "construction": construction,
            "amplification": amplification, "verification": verification,
            "limitations": limitations, "references": refs}
