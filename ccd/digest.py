"""Virtual digests and diagnostic screening -- the Restriction Analyzer gap.

Two questions this answers that the engine could not:

  1. If I cut this plasmid with these enzymes, what do I see on a gel?
  2. Which single enzyme tells a correct clone apart from the parent vector?

The second is the one that matters at the bench. After ligation and
transformation you have colonies, most of which carry religated parent. A
diagnostic digest is how you pick the right ones before paying for
sequencing, and choosing the enzyme for it is a real design decision: the
pattern has to differ from the parent's, and the bands have to be far enough
apart to read on an agarose gel.

Band resolution is treated honestly. On a standard 1% agarose gel:

  * fragments under ~100 bp run off the front or smear into the dye front;
  * two fragments differing by less than ~10% co-migrate as one band;
  * fragments over ~10 kb compress together at the top.

So "three fragments" on paper can be two visible bands in reality, and a
screen that relies on separating 4,100 bp from 4,300 bp will not work. The
scoring below rejects those rather than reporting them.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq

# Gel reality, stated once so the thresholds are visible rather than buried.
MIN_VISIBLE_BP = 100         # below this a band is lost in the dye front
MAX_RESOLVED_BP = 10_000     # above this bands compress at the top
RESOLUTION = 0.10            # two bands must differ by >10% to be told apart


def fragments(seq: str, *enzyme_names: str,
              circular: bool = True) -> list[int]:
    """Fragment lengths from a digest, largest first.

    A circular molecule cut n times gives n fragments; a linear one gives
    n+1. Bio.Restriction reports cut positions, so the lengths are the gaps
    between them, wrapping round the origin when the molecule is circular.
    """
    seq = seq.upper()
    n = len(seq)
    cuts: list[int] = []
    for name in enzyme_names:
        enz = getattr(R, name, None)
        if enz is None:
            continue
        cuts.extend(enz.search(Seq(seq), linear=not circular))
    cuts = sorted(set(cuts))
    if not cuts:
        return [n]
    if circular:
        out = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
        out.append(n - cuts[-1] + cuts[0])
    else:
        out = [cuts[0] - 1]
        out += [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
        out.append(n - cuts[-1] + 1)
    return sorted((f for f in out if f > 0), reverse=True)


def visible_bands(sizes: list[int]) -> list[int]:
    """What a 1% agarose gel actually shows: co-migrating fragments merged
    into one band and anything below the dye front dropped."""
    big = sorted((s for s in sizes if s >= MIN_VISIBLE_BP), reverse=True)
    bands: list[int] = []
    for s in big:
        if bands and (bands[-1] - s) / bands[-1] < RESOLUTION:
            continue                      # co-migrates with the band above
        bands.append(s)
    return bands


@dataclass
class DiagnosticDigest:
    enzyme: str
    construct_sizes: list[int]
    parent_sizes: list[int]
    construct_bands: list[int]
    parent_bands: list[int]
    score: float
    notes: list[str] = field(default_factory=list)

    @property
    def distinguishes(self) -> bool:
        return self.construct_bands != self.parent_bands

    def summary(self) -> str:
        c = ", ".join(f"{b:,}" for b in self.construct_bands)
        p = ", ".join(f"{b:,}" for b in self.parent_bands)
        return (f"{self.enzyme}: correct clone gives {len(self.construct_bands)}"
                f" band(s) at {c} bp; parent gives "
                f"{len(self.parent_bands)} at {p} bp")


def _score(construct_bands: list[int], parent_bands: list[int]) -> float:
    """Prefer a screen that is easy to read: few bands, all well resolved,
    and obviously different from the parent."""
    if construct_bands == parent_bands:
        return 0.0
    s = 50.0
    n = len(construct_bands)
    if 2 <= n <= 4:
        s += 25
    elif n == 1:
        s += 10                       # linearisation only: weaker evidence
    else:
        s -= 5 * (n - 4)              # a ladder is hard to read
    # a clear size difference in the largest band reads at a glance
    if construct_bands and parent_bands:
        big_c, big_p = construct_bands[0], parent_bands[0]
        if big_p and abs(big_c - big_p) / max(big_c, big_p) > 0.15:
            s += 15
    if any(b > MAX_RESOLVED_BP for b in construct_bands):
        s -= 10
    if len(construct_bands) != len(parent_bands):
        s += 10                       # a band count difference is unambiguous
    return max(0.0, s)


def choose_diagnostic(construct: str, parent: str, *,
                      candidates: tuple[str, ...] = (),
                      circular: bool = True,
                      limit: int = 5) -> list[DiagnosticDigest]:
    """Rank single enzymes that tell the recombinant from the parent."""
    from .enzymes import candidate_enzymes
    names = candidates or tuple(candidate_enzymes())
    out: list[DiagnosticDigest] = []
    for name in names:
        enz = getattr(R, name, None)
        if enz is None:
            continue
        cs = fragments(construct, name, circular=circular)
        ps = fragments(parent, name, circular=circular)
        if len(cs) <= 1 and len(ps) <= 1 and cs == ps:
            continue                   # cuts neither molecule
        cb, pb = visible_bands(cs), visible_bands(ps)
        if not cb:
            continue
        sc = _score(cb, pb)
        if sc <= 0:
            continue
        notes = []
        if len(cs) != len(cb):
            notes.append(f"{len(cs) - len(cb)} fragment(s) not visible "
                         f"(<{MIN_VISIBLE_BP} bp or co-migrating)")
        out.append(DiagnosticDigest(name, cs, ps, cb, pb, round(sc, 1), notes))
    out.sort(key=lambda d: (-d.score, len(d.construct_bands), d.enzyme))
    return out[:limit]


def gel_rows(sizes: list[int], ladder: tuple[int, ...] = (
        10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250)
        ) -> list[dict]:
    """Each fragment placed against a 1 kb ladder, for the report table."""
    rows = []
    for s in sorted(sizes, reverse=True):
        near = min(ladder, key=lambda L: abs(L - s))
        rows.append({
            "fragment_bp": f"{s:,}",
            "nearest_ladder_band": f"{near:,}",
            "visible": "yes" if s >= MIN_VISIBLE_BP else
                       f"no (<{MIN_VISIBLE_BP} bp)",
        })
    return rows
