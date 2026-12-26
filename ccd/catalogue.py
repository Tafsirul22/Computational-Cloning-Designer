"""A catalogue of backbones, indexed from real sequence files.

The complaint this answers is "it can't provide suitable insertion areas":
one hard-coded backbone means one set of sites, and when a gene collides
with all of them the tool has nothing else to offer. A catalogue turns that
into a search -- if pET-28a will not take this insert, something else might.

WHY THIS STORES FILES AND NOT FACTS
===================================
A catalogue of vector properties typed out from memory is a catalogue of
plausible errors: the wrong resistance marker or a site that is not really
unique is worse than no entry, because a design will be built on it. So an
entry is a GenBank file plus a citation, and every property the engine uses
-- size, parts, which enzymes cut it once, where the cassette is -- is
computed from that sequence when the catalogue is indexed. Metadata the
sequence cannot provide is carried only as provenance, never used to decide.

This also makes the catalogue grow the way the user wanted: vectors sourced
from papers and repositories are added as files, and the index picks up
whatever they really contain.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

from Bio import Restriction as R
from Bio import SeqIO
from Bio.Seq import Seq

from .denovo import harvest


@dataclass
class CatalogueEntry:
    name: str
    path: str
    size: int
    circular: bool
    roles: tuple[str, ...]              # plasmid roles actually annotated
    unique_cutters: tuple[str, ...]     # enzymes cutting exactly once
    # A unique cutter is not necessarily a usable one. An enzyme that cuts
    # once inside KanR still destroys the vector: the plasmid stops being
    # selectable and no colony survives. So the enzymes that may actually
    # open the backbone are recorded separately -- those cutting once, in
    # the cassette, and clear of every essential part.
    openable: tuple[str, ...] = ()
    window: tuple[int, int] | None = None
    reference: str = ""
    host: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def is_expression_vector(self) -> bool:
        """A backbone that can express, not merely carry, an insert."""
        return {"promoter", "rbs"} <= set(self.roles)

    def summary(self) -> str:
        return (f"{self.name}: {self.size:,} bp, "
                f"{len(self.openable)} of {len(self.unique_cutters)} unique "
                f"cutters usable (the rest cut essential parts), "
                f"roles {', '.join(sorted(self.roles))}"
                + (f" [{self.reference}]" if self.reference else ""))


# Feature kinds that must survive the digest for the plasmid to work at all.
ESSENTIAL_TYPES = {"rep_origin", "rbs", "terminator", "promoter"}
ESSENTIAL_LABELS = ("kanr", "ampr", "cmr", "tetr", "specr", "bla", "neo",
                    "aph", "laci", "arac", "rop", "ori", "bom")


def _essential_spans(record) -> tuple[tuple[str, int, int], ...]:
    """1-based inclusive spans that a cloning cut must not fall inside."""
    out = []
    for f in record.features:
        q = f.qualifiers
        lab = str((q.get("label") or q.get("gene") or q.get("note")
                   or [f.type])[0])
        if (f.type.lower() in ESSENTIAL_TYPES
                or any(h in lab.lower() for h in ESSENTIAL_LABELS)):
            out.append((lab, int(f.location.start) + 1, int(f.location.end)))
    return tuple(out)


def _unique_cutters(seq: str, circular: bool,
                    names: tuple[str, ...]) -> tuple[str, ...]:
    out = []
    s = Seq(seq)
    for n in names:
        enz = getattr(R, n, None)
        if enz is None:
            continue
        if len(enz.search(s, linear=not circular)) == 1:
            out.append(n)
    return tuple(out)


def _openable(seq: str, circular: bool, unique: tuple[str, ...],
              essential: tuple[tuple[str, int, int], ...],
              window: tuple[int, int] | None) -> tuple[str, ...]:
    """Of the unique cutters, the ones that open the cassette without
    cutting through anything the plasmid needs."""
    out = []
    s = Seq(seq)
    for n in unique:
        pos = getattr(R, n).search(s, linear=not circular)
        if len(pos) != 1:
            continue
        cut = pos[0]
        if window and not (window[0] <= cut <= window[1]):
            continue
        if any(a <= cut <= b for _, a, b in essential):
            continue
        out.append(n)
    return tuple(out)


def index_file(path: str | Path, *, reference: str = "", host: str = "",
               name: str = "") -> CatalogueEntry:
    """Read one vector file and compute what the engine needs from it."""
    from .enzymes import candidate_enzymes
    path = Path(path)
    rec = SeqIO.read(str(path), "genbank")
    seq = str(rec.seq).upper()
    topo = str(rec.annotations.get("topology", "circular")).lower()
    circular = topo != "linear"
    parts = harvest(rec, source=name or path.stem)
    from .pipeline import _cassette_window
    window = _cassette_window(rec)
    essential = _essential_spans(rec)
    unique = _unique_cutters(seq, circular, tuple(candidate_enzymes()))
    entry = CatalogueEntry(
        name=name or (rec.name if rec.name and rec.name != "." else path.stem),
        path=str(path), size=len(seq), circular=circular,
        roles=tuple(sorted(parts)),
        unique_cutters=unique,
        openable=_openable(seq, circular, unique, essential, window),
        window=window,
        reference=reference, host=host)
    for role in ("origin", "marker"):
        if role not in parts:
            entry.notes.append(f"no {role} annotated; it may still be present "
                               f"but the file does not mark it")
    return entry


def index_directory(folder: str | Path) -> list[CatalogueEntry]:
    """Index every GenBank file in a folder. This is how the catalogue grows."""
    folder = Path(folder)
    out = []
    for p in sorted(folder.glob("*.gb")) + sorted(folder.glob("*.gbk")):
        try:
            out.append(index_file(p))
        except Exception as exc:                       # noqa: BLE001
            print(f"  skipped {p.name}: {type(exc).__name__}: {exc}")
    return out


def save(entries: list[CatalogueEntry], path: str | Path) -> None:
    Path(path).write_text(
        json.dumps([asdict(e) for e in entries], indent=1), encoding="utf-8")


def load(path: str | Path) -> list[CatalogueEntry]:
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    return [CatalogueEntry(**{**r, "roles": tuple(r["roles"]),
                              "unique_cutters": tuple(r["unique_cutters"]),
                              "openable": tuple(r.get("openable", ())),
                              "window": (tuple(r["window"])
                                         if r.get("window") else None)})
            for r in raw]


@dataclass
class Match:
    entry: CatalogueEntry
    usable_pairs: tuple[tuple[str, str], ...]
    score: float

    def summary(self) -> str:
        pairs = ", ".join(f"{a} + {b}" for a, b in self.usable_pairs[:3])
        return (f"{self.entry.name} ({self.entry.size:,} bp): "
                f"{len(self.usable_pairs)} usable pair(s) -- {pairs}")


def select(entries: list[CatalogueEntry], insert: str, *,
           need_expression: bool = True,
           limit: int = 5) -> list[Match]:
    """Rank backbones by whether they can take THIS insert directionally.

    A pair is usable when both enzymes cut the backbone exactly once and
    neither cuts the insert, and their overhangs differ so the insert can
    only go in one way round.
    """
    insert = insert.upper()
    seq = Seq(insert)
    out: list[Match] = []
    for e in entries:
        if need_expression and not e.is_expression_vector:
            continue
        clean = [n for n in (e.openable or ())
                 if not getattr(R, n).search(seq, linear=True)]
        pairs = []
        for i, a in enumerate(clean):
            ea = getattr(R, a)
            if not str(ea.ovhgseq):
                continue                      # blunt: not directional
            for b in clean[i + 1:]:
                eb = getattr(R, b)
                if not str(eb.ovhgseq):
                    continue
                if str(ea.ovhgseq) == str(eb.ovhgseq):
                    continue
                pairs.append((a, b))
        if not pairs:
            continue
        score = len(pairs) + (10 if e.is_expression_vector else 0)
        out.append(Match(entry=e, usable_pairs=tuple(pairs[:40]),
                         score=float(score)))
    out.sort(key=lambda m: (-m.score, m.entry.size))
    return out[:limit]
