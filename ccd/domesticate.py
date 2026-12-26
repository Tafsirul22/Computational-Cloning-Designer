"""Rung 4: remove an internal restriction site with synonymous codons.

The Type IIS rung fails when the insert already contains a site for every
usable Type IIS enzyme. REN came close -- only 3 of 15 four-base cutters were
clean -- and a gene where none are clean has no design at all under the rungs
above. Domestication removes the obstruction instead of working around it:
the codons carrying the site are swapped for synonymous ones, so the DNA
changes and the protein does not.

The optimisation is done by DNA Chisel (MIT, Edinburgh Genome Foundry), which
is a published constraint solver for exactly this. `resolve_constraints()` is
called WITHOUT `optimize()` on purpose: resolving makes the minimum edits
needed to satisfy the constraint, while optimising would recode the whole
gene for codon usage. A cloning fix should change as little as possible, so
the user can still recognise their own sequence.

WHAT THIS COSTS THE USER, which the report must not bury
========================================================
A primer tail can only change bases near the ends of the amplicon. A site in
the middle of a 4 kb CDS cannot be edited by PCR from cDNA at all -- the
template still carries it. So a domesticated insert is no longer "amplify
from cDNA": it has to be ordered as a synthetic gene, or built by
overlap-extension PCR in two steps. That is a different experiment with a
different cost, so every change is classified by whether a primer can reach
it, and the verdict is stated rather than implied.

Nothing here is trusted to the library. Each result is verified locally: the
translated protein must be identical, the length unchanged, the stop codon
intact, and the target sites actually gone. If any of those fails the result
is discarded rather than reported.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq

# How far from either end a primer tail can realistically carry a change.
# Beyond this the template itself has to be different.
PRIMER_REACH_NT = 45


@dataclass
class Change:
    position: int                 # 1-based in the CDS
    was: str
    now: str
    codon_index: int              # 1-based codon number
    codon_was: str
    codon_now: str

    @property
    def residue(self) -> str:
        return str(Seq(self.codon_was).translate())


@dataclass
class Domestication:
    enzyme: str
    original: str
    sequence: str                 # the domesticated CDS
    changes: list[Change]
    sites_removed: list[int]
    notes: list[str] = field(default_factory=list)

    @property
    def n_changes(self) -> int:
        return len(self.changes)

    @property
    def primer_reachable(self) -> bool:
        """True when every change is close enough to an end that a primer
        tail can introduce it, so the gene need not be synthesised."""
        n = len(self.original)
        return all(c.position <= PRIMER_REACH_NT
                   or c.position > n - PRIMER_REACH_NT
                   for c in self.changes)

    @property
    def template_requirement(self) -> str:
        if self.primer_reachable:
            return ("every change sits within "
                    f"{PRIMER_REACH_NT} nt of an end, so the primers can "
                    "carry them and the template stays your cDNA")
        return ("at least one change is internal, so PCR from cDNA cannot "
                "introduce it: order the insert as a synthetic gene, or "
                "build it by overlap-extension PCR in two steps")

    def summary(self) -> str:
        where = ", ".join(f"{c.codon_was}->{c.codon_now} at codon "
                          f"{c.codon_index} ({c.residue})"
                          for c in self.changes[:4])
        more = "" if self.n_changes <= 4 else f", +{self.n_changes - 4} more"
        return (f"{self.enzyme}: {self.n_changes} silent change(s) -- {where}"
                f"{more}. The protein is unchanged. {self.template_requirement}")


def _changes_between(old: str, new: str) -> list[Change]:
    out: list[Change] = []
    for i, (a, b) in enumerate(zip(old, new)):
        if a == b:
            continue
        ci = i // 3
        out.append(Change(position=i + 1, was=a, now=b, codon_index=ci + 1,
                          codon_was=old[ci * 3:ci * 3 + 3],
                          codon_now=new[ci * 3:ci * 3 + 3]))
    return out


def domesticate(cds: str, enzyme: str) -> tuple[Domestication | None,
                                                list[str]]:
    """Remove every `enzyme` site from `cds` using synonymous codons only."""
    cds = cds.upper()
    reasons: list[str] = []
    if len(cds) % 3:
        return None, [f"CDS length {len(cds)} is not a multiple of three, so "
                      f"the reading frame cannot be enforced"]
    enz = getattr(R, enzyme, None)
    if enz is None:
        return None, [f"unknown enzyme {enzyme}"]
    before = enz.search(Seq(cds), linear=True)
    if not before:
        return None, [f"{enzyme} does not cut the insert; nothing to remove"]

    try:
        from dnachisel import (AvoidPattern, DnaOptimizationProblem,
                              EnforceTranslation)
    except ImportError:                                  # pragma: no cover
        return None, ["dnachisel is not installed, so sites cannot be "
                      "removed by synonymous substitution"]

    try:
        problem = DnaOptimizationProblem(
            sequence=cds,
            constraints=[EnforceTranslation(),
                         AvoidPattern(f"{enzyme}_site", strand="both")],
            logger=None)
        problem.resolve_constraints()
        new = str(problem.sequence).upper()
    except Exception as exc:                             # noqa: BLE001
        return None, [f"{enzyme}: no synonymous substitution removes the "
                      f"site(s) ({type(exc).__name__}: {exc})"]

    # ---- verify, rather than trust -----------------------------------
    if len(new) != len(cds):
        return None, [f"{enzyme}: length changed {len(cds)} -> {len(new)}"]
    old_prot = str(Seq(cds).translate())
    new_prot = str(Seq(new).translate())
    if old_prot != new_prot:
        return None, [f"{enzyme}: the protein changed, so the substitution "
                      f"was not silent"]
    if cds[-3:] != new[-3:]:
        return None, [f"{enzyme}: the stop codon changed "
                      f"{cds[-3:]} -> {new[-3:]}"]
    after = enz.search(Seq(new), linear=True)
    if after:
        return None, [f"{enzyme}: {len(after)} site(s) still present at "
                      f"{after} after optimisation"]

    changes = _changes_between(cds, new)
    if not changes:
        return None, [f"{enzyme}: nothing changed but the site is reported "
                      f"gone, which cannot both be true"]
    d = Domestication(enzyme=enzyme, original=cds, sequence=new,
                      changes=changes, sites_removed=list(before))
    if not d.primer_reachable:
        d.notes.append("insert must be synthesised or built by "
                       "overlap-extension PCR")
    return d, reasons


def cheapest(cds: str, enzymes: tuple[str, ...]) -> tuple[
        Domestication | None, list[str]]:
    """Domesticate against whichever enzyme costs the fewest changes.

    Preference order: fewest base changes first, then changes a primer can
    reach, so an insert that can still be amplified from cDNA beats one that
    has to be synthesised.
    """
    results: list[Domestication] = []
    reasons: list[str] = []
    for name in enzymes:
        d, why = domesticate(cds, name)
        if d is None:
            reasons.extend(why)
        else:
            results.append(d)
    if not results:
        return None, reasons
    results.sort(key=lambda d: (not d.primer_reachable, d.n_changes, d.enzyme))
    return results[0], reasons
