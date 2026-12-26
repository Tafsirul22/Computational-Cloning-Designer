"""A ready-to-paste prompt describing what this run produced.

The brief in `agent_brief` explains the tool in general. This is different:
it is written per run and names that run's own numbers and files, so an
agent handed it can write up the work without re-deriving anything or
guessing at a filename.

Two rules shape it.

First, it states only what the run actually found. Where a check failed, the
prompt says so, because an agent told "the design is validated" will write
that the design is validated. The failures are the part a write-up most
needs to get right.

Second, it asks for the sequences to be used rather than retyped. Primers and
constructs are the one thing a language model must never regenerate from
memory: a single wrong base is invisible in prose and fatal at the bench, and
every one of them is already in the files this prompt points at.
"""

from __future__ import annotations

from pathlib import Path

HEADER = "PROMPT FOR AN AI AGENT -- copy everything below this line"
RULE = "-" * 72


def _files(outdir: Path) -> dict[str, list[str]]:
    """What this run actually wrote, by folder, as relative paths."""
    found: dict[str, list[str]] = {}
    if not outdir.exists():
        return found
    for sub in ("sequences", "figures", "tables", "analysis", "report",
                "input"):
        d = outdir / sub
        if not d.exists():
            continue
        names = sorted(p.name for p in d.iterdir() if p.is_file())
        if names:
            found[sub] = names
    return found


def _rows(ctx: dict, key: str, columns: tuple[str, ...]) -> list[str]:
    out = []
    for row in ctx.get("tables", {}).get(key, []) or []:
        bits = [f"{c}={row[c]}" for c in columns if c in row]
        if bits:
            out.append("    " + "; ".join(str(b) for b in bits))
    return out


def build(ctx: dict, outdir: str | Path) -> str:
    """Render the per-run prompt."""
    outdir = Path(outdir)
    req = ctx.get("request", {}) or {}
    gene = req.get("gene_symbol", "the gene")
    organism = req.get("organism", "")
    vector = req.get("vector_name", "the vector")
    acc = ctx.get("resolved_accession") or req.get("accession", "")
    route = ctx.get("route", "restriction")
    blocking = ctx.get("blocking", []) or []

    checks = ctx.get("tables", {}).get("construct_checks", []) or []
    key = next((k for k in (checks[0] if checks else {}) if "check" in k.lower()),
               None)
    failed = [r[key] for r in checks
              if key and str(r.get("result", "")).upper().startswith("FAIL")]
    flagged = [r[key] for r in checks
               if key and str(r.get("result", "")).upper().startswith("FLAG")]

    route_text = {
        "restriction": ("conventional directional restriction cloning: the "
                        "vector and the insert are cut with the same two "
                        "enzymes and ligated"),
        "type_iis": ("restriction cloning where the insert's overhangs are "
                     "added by PCR with Type IIS tails. The vector is still "
                     "opened with ordinary enzymes; because the two digests "
                     "are separate, sites for the Type IIS enzyme elsewhere "
                     "in the vector do not matter"),
        "type_iis_domesticated": ("as type_iis, but an internal site was "
                                  "removed from the insert by synonymous "
                                  "codon substitution, so the ordered DNA is "
                                  "not the wild-type sequence"),
        "de_novo_vector": ("no existing backbone could take this insert, so "
                           "a vector was proposed from parts. That plasmid "
                           "DOES NOT EXIST and must be synthesised"),
    }.get(route, route)

    L: list[str] = []
    add = L.append
    add(HEADER)
    add(RULE)
    add("")
    add(f"You are writing up a gene-cloning design for {gene}"
        + (f" ({organism})" if organism else "") + ".")
    add("")
    add("The design has already been computed. Your job is to explain it, "
        "not to redesign it or to invent any sequence.")
    add("")
    add("WHAT WAS DESIGNED")
    add(f"  Gene            {gene}" + (f" ({organism})" if organism else ""))
    if acc:
        add(f"  Source record   {acc}, a curated RefSeq mRNA (spliced, so it "
            f"carries no introns)")
    add(f"  Vector          {vector}")
    add(f"  Strategy        {route} -- {route_text}")
    if ctx.get("chosen_pair"):
        add(f"  Enzymes         {ctx['chosen_pair']}")
    if ctx.get("type_iis_enzyme"):
        add(f"  Type IIS        {ctx['type_iis_enzyme']}"
            + (f" (interchangeable with "
               f"{', '.join(ctx.get('type_iis_alternatives') or [])})"
               if ctx.get("type_iis_alternatives") else ""))
    if ctx.get("domesticated"):
        changes = ctx.get("domestication_changes") or []
        add(f"  Domestication   {len(changes)} silent codon change(s) to "
            f"remove {ctx.get('domestication_enzyme')} sites; the protein is "
            f"unchanged")
        if ctx.get("domestication_needs_synthesis"):
            add("                  at least one change is internal, so the "
                "insert must be synthesised rather than amplified from cDNA")
    if ctx.get("denovo_vector"):
        add(f"  Proposed vector {ctx.get('denovo_vector_size'):,} bp opened "
            f"with {ctx.get('denovo_vector_pair')} -- must be synthesised")
    if ctx.get("construct_len"):
        add(f"  Final construct {ctx['construct_len']:,} bp")
    add("")

    prim = _rows(ctx, "final_primers",
                 ("name", "full_sequence", "total_length", "tm", "gc"))
    if prim:
        add("PRIMERS AS DESIGNED -- copy these exactly, never retype them")
        L.extend(prim)
        add("")

    add("WHAT THE CHECKS SAID")
    if failed:
        add("  These checks FAILED. Say so in the write-up; do not describe "
            "the design as fully validated:")
        for f in failed:
            add(f"    FAILED  {f}")
    else:
        add("  Every structural check passed (identity, orientation, reading "
            "frame, both junctions).")
    for f in flagged:
        add(f"    FLAG    {f}")
    if blocking:
        add("  Unresolved problems:")
        for b in blocking:
            add(f"    {b}")
    add("")

    files = _files(outdir)
    if files:
        add("FILES FROM THIS RUN -- use these rather than describing them "
            "from memory")
        for sub, names in files.items():
            add(f"  {sub}/")
            for n in names:
                add(f"    {n}")
        add("")

    add("HOW TO WRITE IT")
    add("  1. Quote sequences, lengths and positions from the files above. "
        "If a number is not in them, say it was not determined rather than "
        "estimating it.")
    add("  2. Explain why these enzymes were chosen -- absent from the "
        "insert, present once in the vector, leaving different overhangs so "
        "the insert can only go in one way round.")
    add("  3. Cover the whole workflow: the source record, primer design, "
        "the digest, ligation, transformation, and how a correct clone is "
        "told from religated parent.")
    add("  4. Report the failed checks above plainly in their own place.")
    add("  5. This is a computed design, not an experiment. Nothing here "
        "has been done at a bench.")
    add("")
    add(RULE)
    return "\n".join(L)


def write(ctx: dict, outdir: str | Path, filename: str = "agent_prompt.txt"
          ) -> Path:
    """Write the prompt beside the report, so it can be copied without Word."""
    outdir = Path(outdir)
    text = build(ctx, outdir)
    target = outdir / "report" / filename
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")
    return target
