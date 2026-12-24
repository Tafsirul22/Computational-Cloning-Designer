"""Primer design and ranking.

Cloning primers must be anchored at the CDS termini, so free Primer3 design is
the wrong tool: left to itself it drifts inward and amplifies a truncated
insert. Instead candidates are enumerated by varying the annealing length at a
fixed anchor, then scored with Primer3's thermodynamic calculators.

Reported Tm is Primer3 nearest-neighbour under the parameters pinned in
TM_CONDITIONS, which travel with every table (AUDIT.md G-12).
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import primer3
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

TM_CONDITIONS = dict(mv_conc=50.0, dv_conc=1.5, dntp_conc=0.6,
                     dna_conc=250.0)
TM_NOTE = ("Primer3 nearest-neighbour; Na+ 50 mM, Mg2+ 1.5 mM, "
           "dNTP 0.6 mM, primer 250 nM")

MIN_LEN, MAX_LEN = 18, 30
TM_TARGET = 60.0


@dataclass
class Primer:
    name: str
    direction: str            # forward | reverse
    anneal: str               # gene-specific region, 5'->3'
    tail: str                 # 5' addition (leader + site), 5'->3'
    tm: float
    gc: float
    hairpin_tm: float
    homodimer_tm: float
    end_stability: float
    score: float
    warnings: list[str]

    @property
    def full(self) -> str:
        return self.tail + self.anneal

    @property
    def length(self) -> int:
        return len(self.full)

    @property
    def anneal_length(self) -> int:
        return len(self.anneal)

    def row(self) -> dict:
        d = asdict(self)
        d["full_sequence"] = self.full
        d["total_length"] = self.length
        d["anneal_length"] = self.anneal_length
        d["warnings"] = "; ".join(self.warnings)
        return d


def _metrics(seq: str) -> dict:
    return {
        "tm": primer3.calc_tm(seq, **TM_CONDITIONS),
        "gc": 100 * gc_fraction(seq),
        "hairpin_tm": primer3.calc_hairpin_tm(seq, **TM_CONDITIONS),
        "homodimer_tm": primer3.calc_homodimer_tm(seq, **TM_CONDITIONS),
        "end_stability": primer3.calc_end_stability(
            seq, seq, **TM_CONDITIONS).dg / 1000.0,
    }


def _score(m: dict, seq: str) -> tuple[float, list[str]]:
    """0-100. Penalties are additive and each one is reported."""
    warn: list[str] = []
    score = 100.0

    dtm = abs(m["tm"] - TM_TARGET)
    score -= dtm * 4.0
    if dtm > 3:
        warn.append(f"Tm {m['tm']:.1f} C is {dtm:.1f} C from the {TM_TARGET:.0f} C target")

    if not 40 <= m["gc"] <= 60:
        score -= 12
        warn.append(f"GC {m['gc']:.0f}% outside 40-60%")

    if m["hairpin_tm"] > 45:
        score -= 18
        warn.append(f"hairpin Tm {m['hairpin_tm']:.1f} C")
    elif m["hairpin_tm"] > 35:
        score -= 7
        warn.append(f"moderate hairpin, Tm {m['hairpin_tm']:.1f} C")

    if m["homodimer_tm"] > 45:
        score -= 15
        warn.append(f"self-dimer Tm {m['homodimer_tm']:.1f} C")

    last5 = seq[-5:].upper()
    gc5 = last5.count("G") + last5.count("C")
    if gc5 >= 4:
        score -= 6
        warn.append("GC-rich 3' end (>=4 G/C in the last 5 nt)")
    if seq[-1].upper() not in "GC":
        score -= 2
        warn.append("no 3' G/C clamp")

    if seq.upper().count("GGGG") or seq.upper().count("CCCC") or \
            seq.upper().count("AAAA") or seq.upper().count("TTTT"):
        score -= 4
        warn.append("run of 4 identical bases")

    return max(0.0, round(score, 1)), warn


def design_candidates(cds: str, *, direction: str, n: int = 5,
                      keep_stop: bool = False) -> list[Primer]:
    """Anchored candidates: forward starts at base 1, reverse ends at the CDS
    3' terminus (or just before the stop codon when the stop is removed)."""
    target = cds if keep_stop or direction == "forward" else cds[:-3]
    out: list[Primer] = []
    for L in range(MIN_LEN, MAX_LEN + 1):
        if direction == "forward":
            anneal = target[:L]
        else:
            anneal = str(Seq(target[-L:]).reverse_complement())
        if len(anneal) < L:
            break
        m = _metrics(anneal)
        s, w = _score(m, anneal)
        out.append(Primer(name="", direction=direction, anneal=anneal,
                          tail="", score=s, warnings=w, **m))
    out.sort(key=lambda p: -p.score)
    top = out[:n]
    tag = "F" if direction == "forward" else "R"
    for i, p in enumerate(top, 1):
        p.name = f"{tag}{i}"
    return top


def add_cloning_tail(p: Primer, *, site: str, leader: str,
                     restore: str = "") -> Primer:
    """5' addition: leader, then the restriction site, then any vector context
    being rebuilt. `restore` sits between the site and the annealing region
    because that is where it lies in the vector."""
    p.tail = (leader + site + (restore or "")).upper()
    return p


def heterodimer(a: Primer, b: Primer) -> float:
    return primer3.calc_heterodimer_tm(a.full, b.full, **TM_CONDITIONS)


def pair_report(fwd: list[Primer], rev: list[Primer],
                amplicon_core: int) -> list[dict]:
    rows = []
    for f in fwd:
        for r in rev:
            het = heterodimer(f, r)
            dtm = abs(f.tm - r.tm)
            pair_score = round((f.score + r.score) / 2
                               - min(dtm * 3, 15)
                               - (12 if het > 45 else 0), 1)
            rows.append({
                "pair": f"{f.name} + {r.name}",
                "forward": f.name, "reverse": r.name,
                "forward_tm": round(f.tm, 1), "reverse_tm": round(r.tm, 1),
                "tm_difference": round(dtm, 1),
                "heterodimer_tm": round(het, 1),
                "amplicon_bp": amplicon_core + len(f.tail) + len(r.tail),
                "pair_score": pair_score,
                "flags": "; ".join(
                    ([f"Tm mismatch {dtm:.1f} C"] if dtm > 3 else [])
                    + ([f"cross-dimer Tm {het:.1f} C"] if het > 45 else [])
                ) or "none",
            })
    rows.sort(key=lambda r: -r["pair_score"])
    return rows
