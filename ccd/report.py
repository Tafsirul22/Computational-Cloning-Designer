"""DOCX report in the assignment's required section order."""

from __future__ import annotations

from datetime import date
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt, RGBColor

INK = RGBColor(0x19, 0x19, 0x19)
MUTED = RGBColor(0x66, 0x66, 0x66)
FLAGC = RGBColor(0xC0, 0x39, 0x2B)


def _style(doc: Document) -> None:
    n = doc.styles["Normal"]
    n.font.name = "Calibri"
    n.font.size = Pt(10.5)
    n.font.color.rgb = INK
    n.paragraph_format.space_after = Pt(6)
    n.paragraph_format.line_spacing = 1.15


def _caption(doc: Document, text: str) -> None:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    r = p.add_run(text)
    r.font.size = Pt(9)
    r.font.color.rgb = MUTED
    r.italic = True


def _table(doc: Document, rows: list[dict], columns=None,
           headers=None) -> None:
    if not rows:
        doc.add_paragraph("No rows.")
        return
    columns = columns or list(rows[0].keys())
    headers = headers or [c.replace("_", " ") for c in columns]
    t = doc.add_table(rows=1, cols=len(columns))
    t.style = "Light Grid Accent 1"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for cell, h in zip(t.rows[0].cells, headers):
        cell.text = ""
        r = cell.paragraphs[0].add_run(str(h))
        r.bold = True
        r.font.size = Pt(9)
    for row in rows:
        cells = t.add_row().cells
        for cell, c in zip(cells, columns):
            cell.text = ""
            r = cell.paragraphs[0].add_run(str(row.get(c, "")))
            r.font.size = Pt(8.5)


def _figure(doc: Document, path: Path, caption: str,
            width_in: float = 6.4) -> None:
    if path and Path(path).exists():
        doc.add_picture(str(path), width=Inches(width_in))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        _caption(doc, caption)


def build_report(ctx: dict, outpath: Path) -> Path:
    """ctx carries every computed value; this module only lays it out."""
    doc = Document()
    _style(doc)
    req = ctx["request"]
    fig = ctx["figures"]

    # ---------------- cover ------------------------------------------
    t = doc.add_paragraph()
    t.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = t.add_run(f"{req['course']} — In-silico cloning design")
    r.bold = True
    r.font.size = Pt(20)
    s = doc.add_paragraph()
    s.alignment = WD_ALIGN_PARAGRAPH.CENTER
    rs = s.add_run(f"{req['gene_symbol']} ({req['organism']}) into "
                   f"{req['vector_name']}")
    rs.font.size = Pt(13)
    rs.font.color.rgb = MUTED
    for line in (req.get("author") or "", f"Generated {date.today():%d %B %Y}",
                 ctx["software"]):
        if not line:
            continue
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        rr = p.add_run(line)
        rr.font.size = Pt(10)
        rr.font.color.rgb = MUTED

    doc.add_paragraph()
    note = doc.add_paragraph()
    nr = note.add_run(
        "Scope. Every result in this report is computational. The laboratory "
        "workflow in sections 5 and 6 is proposed, not performed, and the "
        "verification outputs in section 7 are predictions, not experimental "
        "evidence.")
    nr.italic = True
    nr.font.size = Pt(9.5)
    nr.font.color.rgb = MUTED

    if ctx.get("blocking"):
        w = doc.add_paragraph()
        wr = w.add_run("Unresolved: " + "; ".join(ctx["blocking"]))
        wr.bold = True
        wr.font.color.rgb = FLAGC
        wr.font.size = Pt(9.5)

    doc.add_page_break()

    # ---------------- 1 gene identification ---------------------------
    doc.add_heading("1. Gene identification", level=1)
    doc.add_paragraph(ctx["text"]["gene"])
    _table(doc, ctx["tables"]["gene"])
    _figure(doc, fig.get("cds_qc"), ctx["captions"].get("cds_qc", ""))
    if ctx["tables"].get("expression"):
        doc.add_heading("1.1 Host expression feasibility", level=2)
        _table(doc, ctx["tables"]["expression"])
        for note_line in ctx["text"].get("expression_notes", []):
            doc.add_paragraph(note_line, style="List Bullet")

    # ---------------- 2 insert preparation -----------------------------
    doc.add_heading("2. Insert preparation and primer design", level=1)
    doc.add_paragraph(ctx["text"]["insert"])
    doc.add_heading("2.1 Candidate primers", level=2)
    doc.add_paragraph(ctx["text"]["primer_method"])
    _table(doc, ctx["tables"]["primers"],
           columns=["name", "direction", "anneal_length", "tm", "gc",
                    "hairpin_tm", "homodimer_tm", "score", "warnings"],
           headers=["Primer", "Direction", "Anneal nt", "Tm °C", "GC %",
                    "Hairpin Tm", "Self-dimer Tm", "Score", "Notes"])
    doc.add_heading("2.2 Final primers with cloning tails", level=2)
    _table(doc, ctx["tables"]["final_primers"],
           columns=["name", "full_sequence", "total_length", "tm", "gc"],
           headers=["Primer", "Sequence 5'→3' (tail lowercase in figure)",
                    "Length nt", "Anneal Tm °C", "GC %"])
    doc.add_heading("2.3 Primer pairings", level=2)
    _table(doc, ctx["tables"]["primer_pairs"])
    _figure(doc, fig.get("primer_map"), ctx["captions"].get("primer_map", ""))

    # ---------------- 3 restriction enzyme selection -------------------
    doc.add_heading("3. Restriction-enzyme selection", level=1)
    doc.add_paragraph(ctx["text"]["enzymes"])
    _figure(doc, fig.get("insert_map"), ctx["captions"].get("insert_map", ""))
    doc.add_heading("3.1 Scoring model", level=2)
    pf = doc.add_paragraph()
    pr = pf.add_run(ctx["text"]["formula"])
    pr.font.name = "Consolas"
    pr.font.size = Pt(8.5)
    doc.add_heading("3.2 Ranked enzyme pairs", level=2)
    _table(doc, ctx["tables"]["enzyme_pairs"])
    _figure(doc, fig.get("enzyme_scores"),
            ctx["captions"].get("enzyme_scores", ""))
    doc.add_heading("3.3 Enzyme properties", level=2)
    _table(doc, ctx["tables"]["enzyme_facts"])

    # ---------------- 4 cloning approach -------------------------------
    doc.add_heading("4. Cloning approach", level=1)
    doc.add_paragraph(ctx["text"]["approach"])
    _figure(doc, fig.get("vector_before"),
            ctx["captions"].get("vector_before", ""))
    _figure(doc, fig.get("cassette"), ctx["captions"].get("cassette", ""))
    _table(doc, ctx["tables"]["vector_features"])

    # ---------------- 5 construction ------------------------------------
    doc.add_heading("5. Recombinant plasmid construction (proposed)", level=1)
    doc.add_paragraph(ctx["text"]["construction"])
    _figure(doc, fig.get("vector_after"),
            ctx["captions"].get("vector_after", ""))
    doc.add_heading("5.1 Construct validation", level=2)
    _table(doc, ctx["tables"]["construct_checks"])

    # ---------------- 6 amplification -----------------------------------
    doc.add_heading("6. Amplification of the recombinant plasmid (proposed)",
                    level=1)
    doc.add_paragraph(ctx["text"]["amplification"])

    # ---------------- 7 verification ------------------------------------
    doc.add_heading("7. Verification (recommended laboratory work)", level=1)
    doc.add_paragraph(ctx["text"]["verification"])

    # ---------------- 8 limitations --------------------------------------
    doc.add_heading("8. Limitations", level=1)
    for line in ctx["text"]["limitations"]:
        doc.add_paragraph(line, style="List Bullet")

    # ---------------- 9 the agent prompt ----------------------------------
    # The report is a .docx because it is meant to be edited. This section
    # exists so the run can be handed to an AI agent without the user having
    # to describe it: the prompt names this run's own numbers and files,
    # including the checks that failed, so an agent cannot write that the
    # design is validated when it is not.
    prompt_text = ctx.get("agent_prompt") or ""
    if prompt_text:
        doc.add_page_break()
        doc.add_heading("9. Prompt for an AI agent", level=1)
        doc.add_paragraph(
            "Copy the block below and paste it to an AI agent, together with "
            "the files this run wrote. It describes what was designed, which "
            "checks failed, and where every sequence can be found, so the "
            "agent quotes the design rather than reinventing it. The same "
            "text is in report/agent_prompt.txt if copying from Word is "
            "awkward.")
        box = doc.add_paragraph()
        box.paragraph_format.space_before = Pt(6)
        run_ = box.add_run(prompt_text)
        run_.font.name = "Consolas"
        run_.font.size = Pt(7.5)
        run_.font.color.rgb = RGBColor(0x19, 0x19, 0x19)

    # ---------------- references and provenance ---------------------------
    doc.add_heading("References and data provenance", level=1)
    _table(doc, ctx["tables"]["provenance"])
    doc.add_paragraph()
    for ref in ctx["text"]["references"]:
        p = doc.add_paragraph(ref)
        p.paragraph_format.space_after = Pt(3)

    outpath.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(outpath))
    return outpath
