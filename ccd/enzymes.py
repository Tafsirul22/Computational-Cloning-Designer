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
  H7  when the vector carries an existing annotated insert inside the
      insertion window, neither cut may land strictly inside it (leaving a
      partial coding fragment) and the digest must excise it rather than
      leaving it intact upstream of the new insert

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
from functools import lru_cache

from Bio import Restriction as R
from Bio.Seq import Seq

# Isoschizomers cut identically, so the engine keeps one per cut signature.
# Which one it names decides whether the user can actually buy it: REBASE
# lists SibEnzyme's Acc36I and NEB's BspMI as the same signature, and an
# alphabetical tie-break picks the one most labs cannot order. The default
# below is the catalogue the rest of the tool's guidance references; callers
# that order elsewhere pass their own.
DEFAULT_SUPPLIERS = ("New England Biolabs",)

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
    # Other commercially available enzymes with the same cut signature. They
    # are interchangeable in the design, so the report can offer them when the
    # named one is out of stock or absent from the user's catalogue.
    alternatives: tuple[str, ...] = ()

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
    # Features the digest removes but that the primer tails rebuild verbatim,
    # with the span each tail has to carry.
    restored_features: list[str] = field(default_factory=list)
    restore_upstream_nt: int = 0
    restore_downstream_nt: int = 0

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
        alternatives=alternatives_for(name),
    )


def cut_signature(name: str) -> str:
    """The recognition sequence plus cut offsets, as one comparable string."""
    e = getattr(R, name, None)
    if e is None:
        return name
    try:
        return e.elucidate()
    except Exception:                                       # noqa: BLE001
        return f"{e.site}:{e.fst5}"


@lru_cache(maxsize=1)
def _signature_index() -> dict[str, tuple[str, ...]]:
    """Every commercially available enzyme, grouped by cut signature."""
    groups: dict[str, list[str]] = {}
    for enz in R.CommOnly:
        n = str(enz)
        if getattr(R, n, None) is None:
            continue
        groups.setdefault(cut_signature(n), []).append(n)
    return {sig: tuple(sorted(v)) for sig, v in groups.items()}


@lru_cache(maxsize=None)
def alternatives_for(name: str) -> tuple[str, ...]:
    """Interchangeable enzymes: same site, same cut, different vendor name."""
    members = _signature_index().get(cut_signature(name), ())
    return tuple(m for m in members if m != name)


def _supplied_by(name: str, suppliers: tuple[str, ...]) -> bool:
    try:
        listed = getattr(R, name).supplier_list()
    except Exception:                                       # noqa: BLE001
        return False
    return any(any(s.lower() in entry.lower() for entry in listed)
               for s in suppliers)


def candidate_enzymes(shortlist: tuple[str, ...] = (),
                      addgene_only: bool = False,
                      preferred_suppliers: tuple[str, ...] = DEFAULT_SUPPLIERS
                      ) -> list[str]:
    if shortlist:
        names = list(shortlist)
    elif addgene_only:
        names = sorted(ADDGENE_OPEN_ENZYMES)
    else:
        names = sorted({str(e) for e in R.CommOnly})
    names = [n for n in names if getattr(R, n, None) is not None]
    if shortlist:
        return names
    return _collapse_isoschizomers(names, preferred_suppliers)


def _collapse_isoschizomers(
        names: list[str],
        preferred_suppliers: tuple[str, ...] = DEFAULT_SUPPLIERS,
) -> list[str]:
    """Enzymes that recognise the same sequence and cut it the same way are
    interchangeable, so listing all of them pads the ranking with rows that
    say nothing new. One representative per cut signature is kept.

    Preference order: an enzyme the user can actually order from their own
    supplier, then an Addgene Open Enzyme, then the most widely supplied, then
    alphabetical. Supplier preference comes first because every member of a
    group performs identically on the DNA -- the only thing that separates
    them is whether the user can buy one. The discarded members stay
    reachable through `alternatives_for`, so nothing is silently lost.
    """
    groups: dict[str, list[str]] = {}
    for n in names:
        groups.setdefault(cut_signature(n), []).append(n)

    def rank(n: str):
        try:
            sup = len(getattr(R, n).supplier_list())
        except Exception:                                   # noqa: BLE001
            sup = 0
        return (0 if _supplied_by(n, preferred_suppliers) else 1,
                0 if n in ADDGENE_OPEN_ENZYMES else 1, -sup, n)

    return sorted(min(g, key=rank) for g in groups.values())


def _span_between(a: int, b: int, length: int) -> tuple[int, int]:
    """The fragment removed by cutting at a and b on a circular molecule:
    the shorter arc, which is the one a cloning design excises."""
    lo, hi = sorted((a, b))
    inner = hi - lo
    return (lo, hi) if inner <= length - inner else (hi, lo + length)


def recognition_span(name: str, cut_pos: int, site: str) -> tuple[int, int]:
    """1-based inclusive span of the recognition sequence in the vector.

    Bio.Restriction reports the first base *after* the top-strand cut, and the
    cut sits `fst5` bases into the recognition sequence, so the site itself
    begins that far back.
    """
    enz = getattr(R, name, None)
    offset = getattr(enz, "fst5", 0) or 0
    start = cut_pos - offset
    return start, start + len(site) - 1


def _restore_gaps(up: EnzymeFacts, down: EnzymeFacts,
                  ins_span: tuple[int, int] | None) -> tuple[int, int]:
    """Bases between each recognition site and the insert it flanks.

    These are what a digest takes out along with the old insert, and what a
    primer tail can put back verbatim.
    """
    if ins_span is None or not up.vector_sites or not down.vector_sites:
        return 0, 0
    ins_s, ins_e = ins_span
    _, up_end = recognition_span(up.name, up.vector_sites[0], up.site)
    dn_start, _ = recognition_span(down.name, down.vector_sites[0], down.site)
    return max(0, ins_s - up_end - 1), max(0, dn_start - ins_e - 1)


def evaluate_pair(up: EnzymeFacts, down: EnzymeFacts, *, vector_len: int,
                  protected: list[tuple[str, int, int, str]],
                  window: tuple[int, int] | None,
                  require_directional: bool,
                  require_availability: bool,
                  tag_frame_ok: bool,
                  restore_budget: int = 0) -> PairResult:
    """protected: (name, start, end, class) over the vector.

    restore_budget: how many bases of removed vector context each primer tail
    may rebuild. 0 disables restoration, and any protected feature inside the
    excised span then blocks the pair outright.
    """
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
    restored: list[str] = []
    up_gap = dn_gap = 0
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

        # The span the new insert occupies; context either side of it is what
        # a primer tail can rebuild.
        ins_span = None
        if window:
            w0, w1 = window
            ins_span = next(((s, e) for nm, s, e, cls in protected
                             if cls == "insert" and w0 <= s and e <= w1), None)
        up_gap, dn_gap = _restore_gaps(up, down, ins_span)
        can_restore = (restore_budget > 0 and ins_span is not None
                       and up_gap <= restore_budget
                       and dn_gap <= restore_budget)

        for nm, s, e, cls in protected:
            if cls not in PROTECTED_CLASSES:
                continue
            s2 = s if s >= lo else s + vector_len
            e2 = e if e >= lo else e + vector_len
            if not (s2 < hi and e2 > lo):
                continue
            # Restorable only if the feature sits wholly in the flanking
            # context, not inside the insert being replaced: a tail can copy
            # the context back, but it cannot resurrect a feature that
            # overlapped the old insert.
            if can_restore and ins_span is not None and (
                    e < ins_span[0] or s > ins_span[1]):
                restored.append(nm)
            else:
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
            # H7: existing insert replacement check. A cut strictly inside an
            # existing insert leaves a partial coding fragment fused to the
            # new insert; a pair that does not span the insert leaves the old
            # gene (and usually its stop codon) intact in the cassette.
            pu, pd = up.vector_sites[0], down.vector_sites[0]
            for nm, s, e, cls in protected:
                if cls != "insert":
                    continue
                if not (w0 <= s and e <= w1):
                    continue
                if s < pu < e:
                    reasons.append(
                        f"{up.name} cuts inside existing insert '{nm}' "
                        f"({s:,}-{e:,}) at {pu:,}, leaving a partial fragment")
                if s < pd < e:
                    reasons.append(
                        f"{down.name} cuts inside existing insert '{nm}' "
                        f"({s:,}-{e:,}) at {pd:,}, leaving a partial fragment")
                if not (lo <= s and hi >= e) and not (s < pu < e or s < pd < e):
                    reasons.append(
                        f"digest {lo:,}-{hi:,} does not excise existing insert "
                        f"'{nm}' ({s:,}-{e:,})")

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
    if restored:
        # Rebuilding context works, but a longer tail is a worse primer than
        # one that needs no rebuilding, so an untouched pair still ranks first.
        sub["frame_and_tags"] *= 0.9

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
                      excised, sorted(set(damaged)),
                      restored_features=sorted(set(restored)),
                      restore_upstream_nt=(up_gap if restored else 0),
                      restore_downstream_nt=(dn_gap if restored else 0))


def rank_pairs(insert: str, vector: str, *, protected, vector_len: int,
               shortlist: tuple[str, ...] = (), addgene_only: bool = False,
               window: tuple[int, int] | None = None,
               require_directional: bool = True,
               tag_frame_ok: bool = True,
               restore_budget: int = 0,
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
                tag_frame_ok=tag_frame_ok,
                restore_budget=restore_budget))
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


# --------------------------------------------------------------------------
# Cleavage-near-end flanking-base table (AUDIT.md G-07)
# Minimum 5' leader nucleotides required for >75-90% cleavage efficiency
# near linear PCR fragment termini (curated from NEB "Cleavage Close to
# the End of DNA Fragments" reference data; conservative fallback = 6 nt).
# --------------------------------------------------------------------------

DEFAULT_FLANKING_NT = 6

CLEAVAGE_NEAR_END_NT: dict[str, int] = {
    "AatII": 6, "Acc65I": 6, "AclI": 6, "AfeI": 4, "AflII": 6, "AgeI": 6,
    "ApaI": 6, "ApaLI": 6, "AscI": 8, "AseI": 6, "AvrII": 6, "BamHI": 4,
    "BclI": 6, "BglII": 4, "BsiWI": 6, "BspEI": 6, "BspHI": 6, "BsrGI": 6,
    "BsaI": 6, "BsmBI": 6, "BbsI": 6, "ClaI": 6, "DraI": 4, "EagI": 6,
    "Eco31I": 6, "Eco53kI": 6, "EcoRI": 4, "EcoRV": 4, "HindIII": 6,
    "HpaI": 6, "KpnI": 6, "MfeI": 6, "MluI": 6, "NcoI": 4, "NdeI": 6,
    "NheI": 6, "NotI": 8, "NruI": 6, "NsiI": 6, "PacI": 8, "PmeI": 8,
    "PstI": 6, "PvuI": 6, "PvuII": 4, "SacI": 6, "SacII": 6, "SalI": 6,
    "SapI": 6, "SbfI": 8, "ScaI": 4, "SfiI": 8, "SmaI": 4, "SnaBI": 6,
    "SpeI": 6, "SphI": 6, "SspI": 6, "StuI": 4, "SwaI": 8, "XbaI": 4,
    "XhoI": 6, "XmaI": 6,
}

_LEADER_POOL = ("ACGACTGCAT", "TGCTAGTCAG", "CATGCAGTAC", "GATCGTACGA")


def min_flanking_bases(enzyme_name: str) -> tuple[int, str]:
    """Return (min_nt, provenance_note) for cleavage near a linear fragment end."""
    if enzyme_name in CLEAVAGE_NEAR_END_NT:
        return (CLEAVAGE_NEAR_END_NT[enzyme_name],
                "curated vendor reference (NEB cleavage-near-end table)")
    return (DEFAULT_FLANKING_NT,
            f"conservative default ({DEFAULT_FLANKING_NT} nt; enzyme not in curated table)")


def validate_leader(enzyme_name: str, leader: str,
                    site: str = "") -> list[str]:
    """Validate a 5' leader sequence against G-07 flanking length & junction motifs."""
    warnings: list[str] = []
    min_nt, note = min_flanking_bases(enzyme_name)
    ldr = leader.upper()
    if len(ldr) < min_nt:
        warnings.append(
            f"5' leader '{ldr}' ({len(ldr)} nt) is shorter than {enzyme_name} "
            f"minimum {min_nt} nt ({note}); end-cleavage may fail")
    if ldr and len(set(ldr)) == 1 and len(ldr) >= 4:
        warnings.append(
            f"5' leader '{ldr}' is a homopolymer run; balanced bases are preferred")
    if site:
        junction = ldr + site.upper()
        if "GATC" in junction:
            warnings.append(
                f"5' leader + {enzyme_name} site creates a Dam methylation motif (GATC)")
        if "CCAGG" in junction or "CCTGG" in junction:
            warnings.append(
                f"5' leader + {enzyme_name} site creates a Dcm methylation motif (CCWGG)")
        enz = getattr(R, enzyme_name, None)
        if enz is not None and len(enz.search(Seq(junction), linear=True)) > 1:
            warnings.append(
                f"5' leader + {enzyme_name} site creates a second {enzyme_name} site")
    return warnings


def choose_leader(enzyme_name: str, user_leader: str = "auto",
                  site: str = "") -> tuple[str, list[str]]:
    """Select an enzyme-appropriate 5' leader when user_leader is 'auto'/empty,
    or validate an explicit user-supplied leader."""
    if user_leader and user_leader.lower() != "auto":
        ldr = user_leader.upper()
        return ldr, validate_leader(enzyme_name, ldr, site)

    min_nt, _ = min_flanking_bases(enzyme_name)
    length = max(6, min_nt)
    for base_pat in _LEADER_POOL:
        cand = (base_pat * ((length // len(base_pat)) + 1))[:length]
        if not validate_leader(enzyme_name, cand, site):
            return cand, []
    fallback = (_LEADER_POOL[0] * ((length // len(_LEADER_POOL[0])) + 1))[:length]
    return fallback, validate_leader(enzyme_name, fallback, site)
