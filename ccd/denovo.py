"""The last rung: propose a vector instead of fitting the insert to one.

Every rung above adapts the insert to a backbone that already exists. When
even domestication cannot make a gene fit -- or when no suitable backbone is
available at all -- the remaining move is to build the vector around the
insert. As the brief for this work put it: we know what has to be in a
vector, so we can propose one.

WHERE THE SEQUENCES COME FROM
=============================
Nothing here is written from memory. Every part is harvested from the
annotated features of a real, citable plasmid the user supplies, so a
proposed vector is a rearrangement of sequences that already work rather
than a plausible-looking invention. A part that the donor does not annotate
is simply absent, and the proposal says so instead of filling the gap.

WHAT A PLASMID NEEDS
====================
  origin of replication   it is copied at all
  selection marker        only transformed cells survive
  promoter                the insert is transcribed
  ribosome binding site   the transcript is translated
  cloning site            the insert can be put in, directionally
  terminator              transcription stops

The repressor (lacI) and its promoter are carried across when the donor has
them, because a T7/lac promoter without lacI is leaky.

THE GUARANTEE THAT MATTERS
==========================
A designed vector is only useful if the two cloning enzymes cut it exactly
once each. That is checked on the finished circular molecule, not assumed
from the parts: a site can be created accidentally at a junction between two
parts that are individually clean. Any candidate failing that is rejected.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq

# Feature labels, lower-cased, that identify each role in the donor record.
ROLE_HINTS: dict[str, tuple[str, ...]] = {
    "origin": ("ori", "rep_origin", "pbr322 ori", "pmb1", "colei", "f1 ori"),
    "marker": ("kanr", "ampr", "cmr", "tetr", "specr", "bla",
               "neo", "aph", "resistance"),
    "promoter": ("t7 promoter", "promoter", "ptac", "ptrc", "para", "plac"),
    "operator": ("lac operator", "operator", "protein_bind"),
    "rbs": ("rbs", "ribosome binding"),
    "terminator": ("terminator", "t7 term"),
    "repressor": ("laci", "arac", "repressor"),
    "tag": ("6xhis", "his", "tag"),
}

# Element order in the proposed plasmid. The expression cassette is kept
# together and placed away from the replication machinery, as in the donors.
LAYOUT = ("origin", "marker", "repressor", "promoter", "operator", "rbs",
          "__MCS__", "terminator")

SPACER = "GCTAGCAAGGAGATATACC"[:0] or ""   # parts are joined directly


@dataclass
class Part:
    role: str
    label: str
    sequence: str
    source: str

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass
class VectorProposal:
    sequence: str
    parts: list[Part]
    upstream: str
    downstream: str
    mcs: str
    notes: list[str] = field(default_factory=list)
    missing: tuple[str, ...] = ()
    spacing: int = 0

    @property
    def size(self) -> int:
        return len(self.sequence)

    @property
    def spans(self) -> list[tuple[str, int, int, str]]:
        """Each part's 1-based inclusive span in the assembled plasmid.

        The pipeline needs these because a proposed vector arrives with no
        GenBank annotation of its own: without them the enzyme filters have
        nothing to protect and would happily cut through the origin.
        """
        out: list[tuple[str, int, int, str]] = []
        at = 1
        for part in self.parts:
            out.append((part.label, at, at + len(part) - 1, part.role))
            at += len(part)
        return out

    @property
    def mcs_span(self) -> tuple[int, int]:
        for label, a, b, role in self.spans:
            if role == "mcs":
                return a, b
        raise ValueError("the proposal carries no polylinker")

    def protected_spans(self) -> list[tuple[str, int, int, str]]:
        """Everything the plasmid needs, in the shape the pipeline expects.

        The polylinker is deliberately absent: it is the one region a
        cloning digest is supposed to cut.
        """
        return [(label, a, b, role) for label, a, b, role in self.spans
                if role != "mcs"]

    def to_record(self, name: str = "de_novo_vector"):
        """An annotated record, so the proposal can be read and ordered."""
        from Bio.SeqFeature import FeatureLocation, SeqFeature
        from Bio.SeqRecord import SeqRecord
        rec = SeqRecord(Seq(self.sequence), id=name[:15], name=name[:15],
                        description=f"vector proposed by {__package__}",
                        annotations={"molecule_type": "ds-DNA",
                                     "topology": "circular"})
        kinds = {"origin": "rep_origin", "marker": "CDS", "promoter": "promoter",
                 "operator": "protein_bind", "rbs": "RBS",
                 "terminator": "terminator", "repressor": "CDS",
                 "repressor_promoter": "promoter", "mcs": "misc_feature"}
        for label, a, b, role in self.spans:
            rec.features.append(SeqFeature(
                FeatureLocation(a - 1, b), type=kinds.get(role, "misc_feature"),
                qualifiers={"label": [label], "note": [f"role: {role}"]}))
        return rec

    def summary(self) -> str:
        made = ", ".join(f"{p.role} ({p.label}, {len(p)} bp)"
                         for p in self.parts)
        return (f"proposed {self.size:,} bp vector opened with "
                f"{self.upstream} + {self.downstream}, start codon "
                f"{self.spacing} nt from the RBS; built from {made}")


def _label(feature) -> str:
    q = feature.qualifiers
    for key in ("label", "gene", "note", "product"):
        if key in q and q[key]:
            return str(q[key][0])
    return feature.type


def _role_of(feature) -> str | None:
    """Map a donor feature onto a plasmid role, by annotation not by guess."""
    lab = _label(feature).lower()
    ftype = feature.type.lower()
    if ftype == "rep_origin":
        return "origin"
    if ftype == "rbs":
        return "rbs"
    if ftype == "terminator":
        return "terminator"
    if ftype == "protein_bind" and "operator" in lab:
        return "operator"
    if ftype == "promoter":
        # lacI's own promoter belongs to the repressor, not the cassette
        return "repressor_promoter" if "laci" in lab else "promoter"
    if ftype == "cds":
        for role in ("marker", "repressor"):
            if any(h in lab for h in ROLE_HINTS[role]):
                return role
    return None


def harvest(record, *, source: str | None = None) -> dict[str, list[Part]]:
    """Collect usable parts from an annotated plasmid record."""
    src = source or (record.id if record.id and record.id != "." else "donor")
    seq = str(record.seq).upper()
    found: dict[str, list[Part]] = {}
    seen: set[tuple[str, int, int]] = set()
    for f in record.features:
        role = _role_of(f)
        if role is None:
            continue
        a, b = int(f.location.start), int(f.location.end)
        key = (role, a, b)
        if key in seen or b <= a:
            continue
        seen.add(key)
        found.setdefault(role, []).append(
            Part(role=role, label=_label(f), sequence=seq[a:b], source=src))
    # prefer the largest candidate per role: the real part over a primer site
    for role in found:
        found[role].sort(key=lambda p: -len(p))
    return found


# A Shine-Dalgarno sequence has to sit a particular distance from the start
# codon: too close or too far and the ribosome does not initiate well. The
# usual working range is 5-12 nt, centred near 7-9.
SD_SPACING_MIN, SD_SPACING_BEST, SD_SPACING_MAX = 5, 8, 12


def rbs_to_atg(upstream: str, lead_pad: int) -> int:
    """Bases between the end of the RBS and the insert's start codon.

    The vector is cut inside the upstream site, and the insert is ligated to
    the overhang that cut leaves, so the spacing is the pad plus however far
    into the recognition sequence the enzyme cuts.
    """
    enz = getattr(R, upstream)
    return lead_pad + (getattr(enz, "fst5", 0) or 0)


def build_mcs(upstream: str, downstream: str, *, pad: str = "AAT",
              lead_pad: int | None = None) -> str:
    """A minimal polylinker carrying exactly the two sites, in order.

    The leading pad is sized so the start codon lands at a workable distance
    from the ribosome binding site, rather than wherever the sites happen to
    put it.
    """
    up = str(getattr(R, upstream).site)
    dn = str(getattr(R, downstream).site)
    if lead_pad is None:
        fst = getattr(getattr(R, upstream), "fst5", 0) or 0
        lead_pad = max(0, SD_SPACING_BEST - fst)
    lead = (pad * 6)[:lead_pad]
    return lead + up + pad + dn + pad


def _unique_once(seq: str, name: str) -> bool:
    enz = getattr(R, name, None)
    if enz is None:
        return False
    return len(enz.search(Seq(seq), linear=False)) == 1


def compose(parts: dict[str, list[Part]], upstream: str, downstream: str,
            *, insert: str = "") -> tuple[VectorProposal | None, list[str]]:
    """Assemble a circular vector carrying a single, unique cloning site pair.

    `insert` is checked but not inserted: the proposal is the empty vector
    the insert will be ligated into, so the caller can run the ordinary
    design against it.
    """
    reasons: list[str] = []
    chosen: list[Part] = []
    missing: list[str] = []
    for role in ("origin", "marker", "promoter", "rbs", "terminator"):
        if parts.get(role):
            chosen.append(parts[role][0])
        else:
            missing.append(role)
    if missing:
        return None, [f"the donor does not annotate: {', '.join(missing)}; "
                      f"a vector cannot be proposed without them"]

    if insert:
        for name in (upstream, downstream):
            if getattr(R, name).search(Seq(insert), linear=True):
                reasons.append(f"{name} cuts the insert")
        if reasons:
            return None, reasons

    mcs = build_mcs(upstream, downstream)
    lead_pad = len(mcs) - (len(str(getattr(R, upstream).site))
                           + len(str(getattr(R, downstream).site))
                           + 6)
    spacing = rbs_to_atg(upstream, lead_pad)
    pieces: list[Part] = []
    for role in LAYOUT:
        if role == "__MCS__":
            pieces.append(Part("mcs", f"{upstream}-{downstream} polylinker",
                               mcs, "designed"))
        elif role == "repressor":
            for r in ("repressor", "repressor_promoter"):
                if parts.get(r):
                    pieces.append(parts[r][0])
        elif parts.get(role):
            pieces.append(parts[role][0])

    seq = "".join(p.sequence for p in pieces)

    # The decisive check, on the finished circle: a junction between two
    # individually clean parts can create a site that makes the digest cut
    # twice and the design worthless.
    for name in (upstream, downstream):
        n = len(getattr(R, name).search(Seq(seq), linear=False))
        if n != 1:
            return None, [f"{name} cuts the proposed backbone {n} time(s), "
                          f"not once"]

    prop = VectorProposal(sequence=seq, parts=pieces, upstream=upstream,
                          downstream=downstream, mcs=mcs,
                          missing=tuple(missing))
    prop.spacing = spacing
    if not SD_SPACING_MIN <= spacing <= SD_SPACING_MAX:
        return None, [f"{upstream} puts the start codon {spacing} nt from the "
                      f"ribosome binding site, outside the workable "
                      f"{SD_SPACING_MIN}-{SD_SPACING_MAX} nt range"]
    for role in ("repressor", "operator"):
        if not parts.get(role):
            prop.notes.append(f"no {role} in the donor; a T7/lac promoter "
                              f"without lacI is leaky")
    return prop, reasons


def propose(parts: dict[str, list[Part]], insert: str, *,
            candidates: tuple[str, ...] = (),
            limit: int = 5) -> tuple[list[VectorProposal], list[str]]:
    """Try enzyme pairs until the backbone is clean, cheapest proposal first."""
    from .enzymes import DEFAULT_SUPPLIERS, _supplied_by, candidate_enzymes
    names = candidates or tuple(candidate_enzymes())
    # Alphabetical order hands back AbsI before AgeI. Prefer enzymes the
    # supplier actually stocks, then the ones with more suppliers, so a
    # proposal can be built with reagents the user can buy.
    def _buyable(n: str) -> tuple:
        try:
            nsup = len(getattr(R, n).supplier_list())
        except Exception:
            nsup = 0
        return (0 if _supplied_by(n, DEFAULT_SUPPLIERS) else 1, -nsup, n)
    names = tuple(sorted(names, key=_buyable))
    clean = [n for n in names
             if not getattr(R, n, None) is None
             and not getattr(R, n).search(Seq(insert), linear=True)
             and str(getattr(R, n).ovhgseq)
             and getattr(R, n).ovhg < 0]        # 5' overhang, directional
    out: list[VectorProposal] = []
    reasons: list[str] = []
    for i, up in enumerate(clean):
        for dn in clean[i + 1:]:
            if str(getattr(R, up).ovhgseq) == str(getattr(R, dn).ovhgseq):
                continue                        # same overhang: not directional
            prop, why = compose(parts, up, dn, insert=insert)
            if prop is None:
                reasons.extend(why[:1])
                continue
            out.append(prop)
            if len(out) >= limit:
                return out, reasons
    return out, reasons
