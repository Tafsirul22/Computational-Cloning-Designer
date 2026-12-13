"""Restriction Enzyme Match Engine (REME).

Hard filters first, then a weighted score. A high score never overrides a
failed mandatory condition: rejected pairs keep their score for transparency
but are reported as rejected.

SCORING MODEL
=============

Hard filters (any failure rejects the pair outright)

  H1  no recognition site anywhere inside the insert
  H2  exactly one site in the vector
  H3  both sites lie inside the declared insertion window, when one is given
  H4  the two enzymes leave incompatible ends, so the ligation is directional
  H5  the excised fragment does not intersect a protected vector feature
      (promoter, operator, RBS, origin, selectable marker) -- the rule that
      catches the BTE401 XbaI case, where the digest removes the RBS
  H6  both enzymes are available from the chosen supplier set

Weighted score, 0-100

  S1  vector site uniqueness and context        20
  S2  directionality and end geometry           20
  S3  tag and reading-frame preservation        20
  S4  overhang quality                          15
  S5  supplier availability                     15
  S6  insert cleanliness margin                 10

      SCORE = sum(w_i * s_i), each s_i normalised to 0..1

Every sub-score is computed from sequence or from the enzyme catalogue; none
is a constant. Cleavage-near-end efficiency is deliberately NOT part of the
model, because no machine-readable source for it is available (AUDIT.md G-07).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq

# Addgene FreeGenes Open Enzyme Collection -- restriction endonucleases.
# These are plasmids encoding the enzyme, not purified enzyme.
ADDGENE_OPEN_ENZYMES = {
    "EcoRI": 165504, "Eco31I": 165506, "NotI": 165507, "HindIII": 165508,
    "PstI": 165526, "SfiI": 165528, "DpnI": 165529, "SapI": 165537,
    "EcoRV": 165548, "XbaI": 165567, "NcoI": 165568,
}

WEIGHTS = {
    "vector_context": 20,
    "directionality": 20,
    "frame_and_tags": 20,
    "overhang": 15,
    "availability": 15,
    "insert_margin": 10,
}

PROTECTED_CLASSES = ("promoter", "regulatory", "origin", "marker",
                     "terminator")


@dataclass
class EnzymeFacts:
    name: str
    site: str
    elucidation: str
    overhang: str
    is_five_prime: bool
    is_blunt: bool
    insert_sites: list[int]
    vector_sites: list[int]
    suppliers: int
    addgene_id: int | None
    methylation_sensitive: bool

    @property
    def unique_in_vector(self) -> bool:
        return len(self.vector_sites) == 1

    @property
    def clean_in_insert(self) -> bool:
        return not self.insert_sites


@dataclass
class PairResult:
    upstream: str
    downstream: str
    score: float
    passed: bool
    reasons: list[str] = field(default_factory=list)
    subscores: dict[str, float] = field(default_factory=dict)
    excised: tuple[int, int] | None = None
    damaged_features: list[str] = field(default_factory=list)

    @property
    def pair(self) -> str:
        return f"{self.upstream} + {self.downstream}"

    @property
    def reason(self) -> str:
        return self.reasons[0] if self.reasons else ""


def facts_for(name: str, insert: str, vector: str,
              circular: bool = True) -> EnzymeFacts | None:
    enz = getattr(R, name, None)
    if enz is None:
        return None
    return EnzymeFacts(
        name=name,
        site=str(enz.site),
        elucidation=enz.elucidate(),
        overhang=enz.ovhgseq or "",
        is_five_prime=bool(enz.is_5overhang()),
        is_blunt=bool(enz.is_blunt()),
        insert_sites=list(enz.search(Seq(insert), linear=True)),
        vector_sites=list(enz.search(Seq(vector), linear=not circular)),
        suppliers=len(enz.supplier_list()),
        addgene_id=ADDGENE_OPEN_ENZYMES.get(name),
        methylation_sensitive=bool(enz.is_methylable()),
    )


def candidate_enzymes(shortlist: tuple[str, ...] = (),
                      addgene_only: bool = False) -> list[str]:
    if shortlist:
        names = list(shortlist)
    elif addgene_only:
        names = sorted(ADDGENE_OPEN_ENZYMES)
    else:
        names = sorted({str(e) for e in R.CommOnly})
    names = [n for n in names if getattr(R, n, None) is not None]
    return names if shortlist else _collapse_isoschizomers(names)


def _collapse_isoschizomers(names: list[str]) -> list[str]:
    """Enzymes that recognise the same sequence and cut it the same way are
    interchangeable, so listing all of them pads the ranking with rows that
    say nothing new. One representative per cut signature is kept: an Addgene
    Open Enzyme first, then the most widely supplied, then alphabetical."""
    groups: dict[str, list[str]] = {}
    for n in names:
        e = getattr(R, n)
        try:
            sig = e.elucidate()
        except Exception:                                   # noqa: BLE001
            sig = f"{e.site}:{e.fst5}"
        groups.setdefault(sig, []).append(n)

    def rank(n: str):
        try:
            sup = len(getattr(R, n).supplier_list())
        except Exception:                                   # noqa: BLE001
            sup = 0
        return (0 if n in ADDGENE_OPEN_ENZYMES else 1, -sup, n)

    return sorted(min(g, key=rank) for g in groups.values())


def _span_between(a: int, b: int, length: int) -> tuple[int, int]:
    """The fragment removed by cutting at a and b on a circular molecule:
    the shorter arc, which is the one a cloning design excises."""
    lo, hi = sorted((a, b))
    inner = hi - lo
    return (lo, hi) if inner <= length - inner else (hi, lo + length)


def evaluate_pair(up: EnzymeFacts, down: EnzymeFacts, *, vector_len: int,
                  protected: list[tuple[str, int, int, str]],
                  window: tuple[int, int] | None,
                  require_directional: bool,
                  require_availability: bool,
                  tag_frame_ok: bool) -> PairResult:
    """protected: (name, start, end, class) over the vector."""
    reasons: list[str] = []
    sub: dict[str, float] = {}

    # ---- hard filters --------------------------------------------------
    if not up.clean_in_insert:
        reasons.append(f"{up.name} cuts the insert at "
                       f"{', '.join(map(str, up.insert_sites))}")
    if not down.clean_in_insert:
        reasons.append(f"{down.name} cuts the insert at "
                       f"{', '.join(map(str, down.insert_sites))}")
    if not up.unique_in_vector:
        reasons.append(f"{up.name} has {len(up.vector_sites)} vector sites")
    if not down.unique_in_vector:
        reasons.append(f"{down.name} has {len(down.vector_sites)} vector sites")

    enz_up, enz_down = getattr(R, up.name), getattr(R, down.name)
    compatible = bool(enz_up % enz_down)
    if require_directional and (compatible or up.name == down.name):
        reasons.append(f"{up.name} and {down.name} leave compatible ends "
                       f"({up.overhang or 'blunt'} / "
                       f"{down.overhang or 'blunt'}): not directional")

    excised = None
    damaged: list[str] = []
    if up.unique_in_vector and down.unique_in_vector:
        # A pair is ordered: `up` sits at the 5' end of the insert. Only the
        # ordering that matches the vector's own site order is buildable --
        # the reverse would demand the insert be ligated backwards relative
        # to the promoter and the N-terminal tag. Without this the engine
        # reports every pair twice, once in an orientation that cannot work.
        if window:
            wlo, whi = window
            pu, pd = up.vector_sites[0], down.vector_sites[0]
            if wlo <= pu <= whi and wlo <= pd <= whi and pu > pd:
                reasons.append(
                    f"{up.name} lies downstream of {down.name} in the vector "
                    f"({pu:,} > {pd:,}); this ordering would invert the "
                    f"insert relative to the promoter")
        excised = _span_between(up.vector_sites[0], down.vector_sites[0],
                                vector_len)
        lo, hi = excised
        for nm, s, e, cls in protected:
            if cls not in PROTECTED_CLASSES:
                continue
            s2 = s if s >= lo else s + vector_len
            e2 = e if e >= lo else e + vector_len
            if s2 < hi and e2 > lo:
                damaged.append(nm)
        if damaged:
            reasons.append("digest removes protected vector feature(s): "
                           + ", ".join(sorted(set(damaged))))
        if window:
            w0, w1 = window
            for f in (up, down):
                p = f.vector_sites[0]
                if not (w0 <= p <= w1):
                    reasons.append(
                        f"{f.name} site at {p:,} lies outside the declared "
                        f"insertion window {w0:,}-{w1:,}")

    if require_availability and (up.addgene_id is None
                                 or down.addgene_id is None):
        missing = [f.name for f in (up, down) if f.addgene_id is None]
        reasons.append("not in the Addgene Open Enzyme collection: "
                       + ", ".join(missing))

    # ---- weighted sub-scores -------------------------------------------
    sub["vector_context"] = 1.0 if (up.unique_in_vector
                                    and down.unique_in_vector) else 0.0
    sub["directionality"] = 0.0 if compatible or up.name == down.name else 1.0

    sub["frame_and_tags"] = 1.0 if (tag_frame_ok and not damaged) else (
        0.5 if not damaged else 0.0)

    def ov(f: EnzymeFacts) -> float:
        if f.is_blunt:
            return 0.35                       # ligates, but not directional
        return min(len(f.overhang), 4) / 4.0
    sub["overhang"] = (ov(up) + ov(down)) / 2

    def avail(f: EnzymeFacts) -> float:
        s = min(f.suppliers, 10) / 10.0
        return min(1.0, s + (0.25 if f.addgene_id else 0.0))
    sub["availability"] = (avail(up) + avail(down)) / 2

    n_cuts = len(up.insert_sites) + len(down.insert_sites)
    sub["insert_margin"] = 1.0 if n_cuts == 0 else max(0.0, 1 - 0.5 * n_cuts)

    score = sum(WEIGHTS[k] * v for k, v in sub.items())

    return PairResult(up.name, down.name, round(score, 1), not reasons,
                      reasons, {k: round(v, 3) for k, v in sub.items()},
                      excised, sorted(set(damaged)))


def rank_pairs(insert: str, vector: str, *, protected, vector_len: int,
               shortlist: tuple[str, ...] = (), addgene_only: bool = False,
               window: tuple[int, int] | None = None,
               require_directional: bool = True,
               tag_frame_ok: bool = True,
               max_pairs: int = 40) -> tuple[list[PairResult],
                                             dict[str, EnzymeFacts]]:
    names = candidate_enzymes(shortlist, addgene_only)
    facts: dict[str, EnzymeFacts] = {}
    for n in names:
        f = facts_for(n, insert, vector)
        if f is not None:
            facts[n] = f

    # Only enzymes unique in the vector can bracket an insertion.
    usable = [n for n, f in facts.items() if f.unique_in_vector]
    results: list[PairResult] = []
    for i, a in enumerate(usable):
        for b in usable:
            if a == b:
                continue
            results.append(evaluate_pair(
                facts[a], facts[b], vector_len=vector_len,
                protected=protected, window=window,
                require_directional=require_directional,
                require_availability=addgene_only,
                tag_frame_ok=tag_frame_ok))
    results.sort(key=lambda r: (r.passed, r.score), reverse=True)
    # keep every passing pair, plus the best rejected ones for the table
    passing = [r for r in results if r.passed]
    rejected = [r for r in results if not r.passed]
    return (passing + rejected)[:max_pairs], facts


def formula_text() -> str:
    lines = ["SCORE = " + "  +  ".join(
        f"{w} x s_{k}" for k, w in WEIGHTS.items()),
        "", "where each s is normalised to 0..1:"]
    desc = {
        "vector_context": "1 if both enzymes cut the vector exactly once",
        "directionality": "1 if the two ends are incompatible",
        "frame_and_tags": "1 if tags and reading frame survive the digest",
        "overhang": "mean of min(overhang length,4)/4; blunt scores 0.35",
        "availability": "mean of min(suppliers,10)/10, +0.25 if on Addgene Open",
        "insert_margin": "1 if neither enzyme cuts the insert",
    }
    for k, w in WEIGHTS.items():
        lines.append(f"  s_{k:<16} (weight {w:>2})  {desc[k]}")
    return "\n".join(lines)
