"""Run configuration, and the interactive prompt that collects it."""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path


@dataclass
class CloningRequest:
    """Everything the run needs. Defaults reproduce the BTE401 marker case."""

    project_name: str = "BTE401_TMEM43_cloning"
    gene_symbol: str = "TMEM43"
    organism: str = "Homo sapiens"
    # Leave the accession blank to have it resolved from the gene symbol and
    # organism above. An NCBI API key is optional and only raises the request
    # rate; it is never required.
    accession: str = "NM_024334"
    ncbi_api_key: str = ""
    cds_span: tuple[int, int] | None = None      # None -> use the annotation

    vector_name: str = "pET-28a(+) derivative"
    vector_file: str = ""                        # GenBank path; required
    expression_host: str = "Escherichia coli BL21(DE3)"
    cloning_host: str = "Escherichia coli DH5-alpha"

    # Cloning intent. These drive the hard filters.
    strategy: str = "restriction"                # restriction | overlap
    want_n_terminal_tag: bool = True
    want_c_terminal_tag: bool = True
    keep_native_stop: bool = False
    directional: bool = True

    # Overlap assembly options (used when strategy == "overlap").
    overlap_engine: str = "gibson"               # gibson | infusion | lic | user
    homology_length: int = 20
    insertion_point: int | None = None
    resume_at: int | None = None

    # Enzyme preference: "" means let the engine choose.
    forward_enzyme: str = ""
    reverse_enzyme: str = ""
    enzyme_shortlist: tuple[str, ...] = ()
    restrict_to_addgene_open: bool = False

    # When the digest would remove vector context that sits between a cut and
    # the insert (a ribosome binding site, a spacer), rebuild it verbatim on
    # the primer tail instead of rejecting the pair. This is the standard
    # bench workaround; it lengthens the primer by the restored span.
    restore_removed_features: bool = True
    max_restore_nt: int = 60                     # per primer tail
    # When no conventional pair survives the hard filters -- which is the
    # normal outcome for a long CDS, since a 6-cutter is absent from 4 kb only
    # by luck -- escalate to Type IIS tails rather than reporting no design.
    # The vector is still opened with ordinary enzymes; only the insert is
    # amplified with tails that build the matching overhangs.
    allow_type_iis: bool = True
    type_iis_shortlist: tuple[str, ...] = ()
    # Last resort, only when no Type IIS enzyme is clean on the insert:
    # swap the codons carrying the site for synonymous ones. The protein is
    # unchanged, but the DNA is, so an internal change means the insert can
    # no longer be amplified from cDNA -- it has to be synthesised. The
    # report says which, and this can be switched off.
    allow_domestication: bool = True
    # The final rung. When no existing backbone can take the insert, the
    # designer proposes one built from parts harvested from the vector that
    # was supplied. The proposal does not exist as a physical plasmid: the
    # whole backbone has to be synthesised or assembled, which is a far
    # larger commitment than any other rung, so the report says so plainly.
    allow_denovo_vector: bool = True

    primer_candidates: int = 5
    leader_bases: str = "auto"                   # "auto" selects >= enzyme min flanking nt (G-07)

    outdir: str = "output"
    author: str = ""
    course: str = "BTE401"

    created_at: str = field(
        default_factory=lambda: datetime.now(timezone.utc).isoformat(
            timespec="seconds"))

    def to_json(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(asdict(self), indent=2), encoding="utf-8")

    @classmethod
    def from_json(cls, path: Path) -> "CloningRequest":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if isinstance(data.get("cds_span"), list):
            data["cds_span"] = tuple(data["cds_span"])
        data["enzyme_shortlist"] = tuple(data.get("enzyme_shortlist", ()))
        data["type_iis_shortlist"] = tuple(data.get("type_iis_shortlist", ()))
        data.pop("created_at", None)
        return cls(**data)


# --------------------------------------------------------------------------
# interactive collection
# --------------------------------------------------------------------------

def _ask(prompt: str, default: str = "") -> str:
    suffix = f" [{default}]" if default else ""
    try:
        got = input(f"  {prompt}{suffix}: ").strip()
    except EOFError:
        got = ""
    return got or default


def _ask_bool(prompt: str, default: bool) -> bool:
    d = "Y/n" if default else "y/N"
    got = _ask(f"{prompt} ({d})", "").lower()
    if not got:
        return default
    return got.startswith("y")


def _ask_span(prompt: str) -> tuple[int, int] | None:
    """Re-prompt until the answer parses. A typo in a coordinate used to end
    the whole run with a traceback and nothing produced."""
    while True:
        raw = _ask(prompt, "")
        if not raw:
            return None
        try:
            a, b = raw.replace("-", "..").replace(":", "..").split("..")
            lo, hi = int(a.strip()), int(b.strip())
        except ValueError:
            print("      Could not read that. Use start..end, "
                  "for example 143..1345.")
            continue
        if lo < 1 or hi <= lo:
            print("      Start must be 1 or more and end must exceed start.")
            continue
        if (hi - lo + 1) % 3:
            print(f"      {hi - lo + 1:,} bp is not a whole number of "
                  f"codons. Enter it again, or leave blank to use the "
                  f"record's own annotation.")
            continue
        return (lo, hi)


def prompt_for_request(defaults: CloningRequest | None = None
                       ) -> CloningRequest:
    """Collect a run configuration from the terminal."""
    d = defaults or CloningRequest()

    print("\n" + "=" * 72)
    print("  COMPUTATIONAL CLONING DESIGNER -- new project")
    print("  Press Enter to accept the value in brackets.")
    print("=" * 72)

    print("\n[1/5] Target gene")
    d.gene_symbol = _ask("Gene symbol", d.gene_symbol)
    d.organism = _ask("Organism", d.organism)
    d.accession = _ask("NCBI nucleotide accession (RefSeq mRNA)", d.accession)
    d.cds_span = _ask_span(
        "CDS span, 1-based inclusive, blank = use the annotation")

    print("\n[2/5] Expression vector")
    d.vector_name = _ask("Vector name", d.vector_name)
    d.vector_file = _ask("Vector file (.gb, .dna, .fasta) or NCBI accession",
                         d.vector_file)
    d.cloning_host = _ask("Cloning host", d.cloning_host)
    d.expression_host = _ask("Expression host", d.expression_host)

    print("\n[3/5] Cloning intent")
    d.strategy = _ask("Strategy (restriction | overlap)", d.strategy)
    d.want_n_terminal_tag = _ask_bool("Keep the N-terminal tag in frame?",
                                      d.want_n_terminal_tag)
    d.want_c_terminal_tag = _ask_bool("Fuse the C-terminal tag?",
                                      d.want_c_terminal_tag)
    d.keep_native_stop = _ask_bool("Retain the insert's native stop codon?",
                                   d.keep_native_stop)

    print("\n[4/5] Enzymes and primers")
    if d.strategy == "overlap":
        d.overlap_engine = _ask("Overlap engine (gibson | infusion | lic | user)",
                                d.overlap_engine)
        d.homology_length = int(_ask("Homology arm length (nt)",
                                     str(d.homology_length)))
    else:
        d.forward_enzyme = _ask("Upstream enzyme, blank = let the engine rank", "")
        d.reverse_enzyme = _ask("Downstream enzyme, blank = let the engine rank", "")
        short = _ask("Restrict to enzymes (comma separated), blank = full catalogue",
                     "")
        d.enzyme_shortlist = tuple(s.strip() for s in short.split(",") if s.strip())
        d.restrict_to_addgene_open = _ask_bool(
            "Only enzymes available from the Addgene Open Enzyme collection?",
            d.restrict_to_addgene_open)
        d.leader_bases = _ask("Leader bases 5' of the restriction site ('auto' = enzyme-validated)",
                              d.leader_bases)
    d.primer_candidates = int(_ask("Primer candidates per direction",
                                   str(d.primer_candidates)))

    print("\n[5/5] Report")
    d.project_name = _ask("Project name", d.project_name)
    d.author = _ask("Author name for the report", d.author)
    d.course = _ask("Course code", d.course)
    d.outdir = _ask("Output directory", d.outdir)

    return d
