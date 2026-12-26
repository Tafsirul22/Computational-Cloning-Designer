"""Dam/Dcm methylation blocking -- the check NEBcutter shows and we did not.

Plasmid DNA grown in a standard laboratory *E. coli* strain is methylated by
two enzymes the strain carries:

  Dam   GATC      methylates the adenine
  Dcm   CCWGG     methylates the internal cytosine

A restriction enzyme whose recognition sequence overlaps one of those motifs
cannot cut methylated DNA, so a digest that is perfect on paper simply fails
at the bench. The classic case is XbaI (TCTAGA): the site itself contains no
GATC, but if the next two bases are TC the context reads TCTAGATC, which does
-- so whether XbaI works depends on the sequence around it, not on the enzyme.
That is why this has to be computed per site rather than looked up per enzyme.

`EnzymeFacts.methylation_sensitive` already recorded Biopython's view of
whether an enzyme is blockable in principle. On its own that is not
actionable: it does not say whether *this* site in *this* vector is affected.
This module answers that question, and the two are combined -- an enzyme
Biopython calls methylable, sitting on a site whose context carries the motif,
is the one worth warning about.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from Bio import Restriction as R
from Bio.Seq import Seq

DAM = "GATC"
DCM = re.compile(r"CC[AT]GG")
DAM_LEN, DCM_LEN = 4, 5

# Strains that carry neither methylase, so a blocked site can still be cut if
# the plasmid is prepared from one of them. Named in the advice rather than
# left for the user to recall.
DAM_DCM_FREE_STRAINS = ("JM110", "SCS110", "INV110", "dam-/dcm- competent cells")


@dataclass
class MethylationHit:
    enzyme: str
    site_start: int                  # 1-based, on the given molecule
    site: str
    context: str                     # site plus the flanks that can overlap
    dam: bool
    dcm: bool
    biopython_methylable: bool

    @property
    def blocked(self) -> bool:
        """Worth acting on: a motif overlaps the site and the enzyme is
        sensitive to it according to the enzyme catalogue."""
        return (self.dam or self.dcm) and self.biopython_methylable

    @property
    def motif(self) -> str:
        return "Dam (GATC)" if self.dam else "Dcm (CCWGG)" if self.dcm else ""

    def advice(self) -> str:
        return (f"{self.enzyme} at {self.site_start:,} overlaps {self.motif} "
                f"in context {self.context}; prepare the plasmid from a "
                f"{DAM_DCM_FREE_STRAINS[0]}-type dam-/dcm- strain, or choose "
                f"another enzyme")


def site_span(name: str, cut_pos: int) -> tuple[int, int]:
    """1-based inclusive span of the recognition sequence.

    Bio.Restriction returns the first base AFTER the top-strand cut, and the
    cut sits fst5 bases into the recognition sequence.
    """
    enz = getattr(R, name)
    start = cut_pos - (getattr(enz, "fst5", 0) or 0)
    return start, start + len(str(enz.site)) - 1


def _window(seq: str, start: int, end: int, pad: int,
            circular: bool) -> tuple[str, int]:
    """The site plus `pad` bases either side; returns (text, offset of site)."""
    n = len(seq)
    lo = start - 1 - pad
    length = (end - start + 1) + 2 * pad
    if circular:
        return "".join(seq[(lo + k) % n] for k in range(length)), pad
    lo2 = max(0, lo)
    return seq[lo2:lo2 + length], start - 1 - lo2


def check_site(seq: str, name: str, cut_pos: int, *,
               circular: bool = True) -> MethylationHit:
    """Is this particular site blocked by Dam or Dcm methylation?"""
    enz = getattr(R, name)
    start, end = site_span(name, cut_pos)
    pad = max(DAM_LEN, DCM_LEN) - 1
    text, off = _window(seq, start, end, pad, circular)
    site_len = end - start + 1
    s0, s1 = off, off + site_len - 1          # the site's span inside `text`

    def overlaps(m_start: int, m_len: int) -> bool:
        return m_start <= s1 and (m_start + m_len - 1) >= s0

    dam = any(overlaps(m.start(), DAM_LEN)
              for m in re.finditer("(?=" + DAM + ")", text))
    dcm = any(overlaps(m.start(), DCM_LEN)
              for m in re.finditer("(?=CC[AT]GG)", text))
    return MethylationHit(
        enzyme=name, site_start=start, site=text[s0:s1 + 1], context=text,
        dam=dam, dcm=dcm,
        biopython_methylable=bool(enz.is_methylable()))


def check_pair(seq: str, upstream: str, downstream: str, *,
               circular: bool = True) -> list[MethylationHit]:
    """Every site of either enzyme on the molecule, with its verdict."""
    out: list[MethylationHit] = []
    for name in (upstream, downstream):
        enz = getattr(R, name, None)
        if enz is None:
            continue
        for pos in enz.search(Seq(seq), linear=not circular):
            out.append(check_site(seq, name, pos, circular=circular))
    return out


def blocked_in(seq: str, *names: str, circular: bool = True
               ) -> list[MethylationHit]:
    """Only the hits that actually warrant a warning."""
    hits = check_pair(seq, *names, circular=circular) if len(names) == 2 else [
        h for n in names for h in check_pair(seq, n, n, circular=circular)]
    seen, out = set(), []
    for h in hits:
        key = (h.enzyme, h.site_start)
        if key in seen:
            continue
        seen.add(key)
        if h.blocked:
            out.append(h)
    return out
