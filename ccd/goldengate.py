"""Type IIS rung: make the ends you need instead of finding them.

A Type II enzyme cuts inside its own recognition sequence, so directional
restriction cloning needs a site that is present in the vector exactly once
and absent from the insert. The chance a given 6-cutter is absent from an
insert falls exponentially with length, so that requirement cannot survive
long coding sequences -- 163 of 250 commercially available enzymes cut inside
the 4,443 bp CFTR CDS.

A Type IIS enzyme cuts a fixed distance *outside* its recognition sequence
(BsaI is GGTCTCN^NNNN_N: one spacer base, then the four bases that become the
overhang). Those four bases are whatever the primer says they are, so a PCR
tail can present any overhang at all, and the recognition sequence itself is
discarded with the stuffer when the amplicon is cut. The junction carries no
scar.

The route this module designs is deliberately conservative: the VECTOR is
still opened with ordinary enzymes, exactly as before, and only the INSERT is
amplified with Type IIS tails whose overhangs are built to match the ends the
vector digest leaves. Because the two molecules are digested separately and
only then ligated, the Type IIS enzyme never meets the vector -- so vector
sites for it do not matter, and only the amplicon has to be clean. That is
what dissolves the CFTR case: Esp3I cuts CFTR zero times while cutting this
vector three times, and under this route those three cuts are irrelevant.

Constraints the geometry imposes, all enforced below:

  * the vector enzymes must leave 5' overhangs, because Type IIS enzymes of
    this class do too, and a 5' end cannot be ligated to a 3' end;
  * the overhang lengths must match -- BsaI/Esp3I/BfuAI leave 4 nt, so they
    pair with 4-nt cutters (XbaI, XhoI, EcoRI, BamHI, NotI), while SapI
    leaves 3 nt and NdeI leaves 2;
  * the chosen enzyme must cut the finished amplicon exactly twice, at the
    two sites the tails introduce and nowhere else -- the core, the rebuilt
    vector context and both junctions are all checked.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq

from .enzymes import DEFAULT_SUPPLIERS, alternatives_for, candidate_enzymes

# Leaders give the enzyme somewhere to sit: cleavage close to the end of a
# fragment is inefficient, so the tail carries a few spare bases outside the
# recognition sequence. Several are offered because a leader must not itself
# complete a new recognition site once the tail is assembled.
LEADER_CANDIDATES = ("TTGCAT", "ACGTAG", "CATTGC", "GTACTT", "TCATGA")
# Spacer bases sit between the recognition sequence and the overhang, and how
# many there are is a property of the enzyme, not a choice: BsaI is
# GGTCTCN^NNNN (one), BfuAI is ACCTGCNNNN^NNNN (four) and BtgZI is
# GCGATGNNNNNNNNNN^NNNN (ten). Getting this wrong puts the cut in the wrong
# place, so the length is read off the enzyme and only the filler is chosen.
SPACER_FILLERS = ("A", "T", "AT", "TA", "AAT", "ATC", "ACT")


def _rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def is_type_iis(name: str) -> bool:
    """True when the enzyme cuts beyond its own recognition sequence."""
    e = getattr(R, name, None)
    if e is None:
        return False
    fst5 = getattr(e, "fst5", None)
    return bool(fst5) and fst5 > len(str(e.site))


def overhang_len(name: str) -> int:
    e = getattr(R, name, None)
    return len(str(e.ovhgseq)) if e is not None else 0


def spacer_len(name: str) -> int:
    """Bases between the recognition sequence and the overhang it cuts out."""
    e = getattr(R, name, None)
    if e is None:
        return 0
    return max(0, (getattr(e, "fst5", 0) or 0) - len(str(e.site)))


def _spacers(width: int) -> list[str]:
    """Candidate fillers of exactly `width` bases."""
    if width <= 0:
        return [""]
    out: list[str] = []
    for f in SPACER_FILLERS:
        s = (f * (width // len(f) + 1))[:width]
        if s not in out:
            out.append(s)
    return out


def type_iis_enzymes(preferred_suppliers: tuple[str, ...] = DEFAULT_SUPPLIERS
                     ) -> list[str]:
    """Orderable Type IIS enzymes that leave a 5' overhang."""
    out = []
    for n in candidate_enzymes(preferred_suppliers=preferred_suppliers):
        if not is_type_iis(n):
            continue
        e = getattr(R, n)
        if not e.is_5overhang() or e.is_blunt():
            continue
        out.append(n)
    return sorted(out)


@dataclass
class TailPlan:
    """One designed amplicon and the two tails that build it."""
    enzyme: str
    alternatives: tuple[str, ...]
    leader: str
    spacer: str
    upstream_overhang: str
    downstream_overhang: str
    # Bases of each recognition site that the fragment must carry because the
    # vector's own side of the cut does not supply them.
    upstream_site_remainder: str
    downstream_site_remainder: str
    forward_tail: str
    reverse_tail: str
    amplicon: str
    insert_fragment: str
    notes: list[str] = field(default_factory=list)

    @property
    def added_nt(self) -> int:
        return len(self.forward_tail) + len(self.reverse_tail)

    @property
    def leading_noncoding(self) -> int:
        """Bases before the insert's own start codon in the fragment."""
        return len(self.upstream_overhang) + len(self.upstream_site_remainder)

    @property
    def enzyme_site(self) -> str:
        return str(getattr(R, self.enzyme).site)


def vector_end_overhangs(up_enzyme: str, down_enzyme: str
                         ) -> tuple[str, str, list[str]]:
    """The 5' overhangs a vector digest presents, and why it may not work."""
    reasons: list[str] = []
    up, dn = getattr(R, up_enzyme, None), getattr(R, down_enzyme, None)
    if up is None or dn is None:
        return "", "", [f"unknown enzyme: {up_enzyme} / {down_enzyme}"]
    for e, label in ((up, up_enzyme), (dn, down_enzyme)):
        if e.is_blunt():
            reasons.append(f"{label} leaves a blunt end; a Type IIS tail "
                           f"always leaves an overhang, so use a blunt "
                           f"PCR product instead")
        elif not e.is_5overhang():
            reasons.append(f"{label} leaves a 3' overhang, which cannot be "
                           f"ligated to the 5' overhang a Type IIS cut makes")
    return str(up.ovhgseq), str(dn.ovhgseq), reasons


def design_tails(core: str, up_enzyme: str, down_enzyme: str, *,
                 upstream_restore: str = "",
                 downstream_restore: str = "",
                 preferred_suppliers: tuple[str, ...] = DEFAULT_SUPPLIERS,
                 shortlist: tuple[str, ...] = (),
                 ) -> tuple[TailPlan | None, list[str]]:
    """Design Type IIS primer tails that fit an ordinary vector digest.

    core                 the insert as it must appear in the construct
    up/down_enzyme       the enzymes opening the vector
    upstream_restore     vector context the digest removes and the forward
                         tail rebuilds (the RBS case), top strand, 5'->3'
    downstream_restore   the same at the other junction, top strand

    Returns the best plan and the reasons every rejected enzyme failed.
    """
    core = core.upper()
    ov_up, ov_dn, reasons = vector_end_overhangs(up_enzyme, down_enzyme)
    if reasons:
        return None, reasons

    # Ligating a conventional digest regenerates both recognition sites, so
    # the fragment that enters the vector carries the part of each site that
    # survives the cut -- for XbaI (T^CTAG_A) that is CTAGA, five bases, not
    # just the four-base overhang. The vector supplies everything on its side
    # of the cut and nothing more, so any base of the site between the
    # overhang and the rebuilt context has to come from the primer. Dropping
    # it deletes a base from the construct and shifts the reading frame.
    up_enz, dn_enz = getattr(R, up_enzyme), getattr(R, down_enzyme)
    extra_up = str(up_enz.site)[(up_enz.fst5 or 0) + len(ov_up):]
    extra_dn = str(dn_enz.site)[:(dn_enz.fst5 or 0)]

    names = list(shortlist) if shortlist else type_iis_enzymes(
        preferred_suppliers)
    if not names:
        return None, ["no orderable Type IIS enzyme leaves a 5' overhang"]

    plans: list[TailPlan] = []
    for name in sorted(names):
        enz = getattr(R, name)
        want = overhang_len(name)
        if want != len(ov_up) or want != len(ov_dn):
            reasons.append(
                f"{name} leaves a {want} nt overhang; the vector digest "
                f"presents {len(ov_up)} nt ({up_enzyme}) and {len(ov_dn)} nt "
                f"({down_enzyme})")
            continue
        site = str(enz.site)
        built = False
        for leader in LEADER_CANDIDATES:
            for spacer in _spacers(spacer_len(name)):
                fwd = (leader + site + spacer + ov_up + extra_up
                       + upstream_restore)
                rev = (leader + site + spacer + ov_dn
                       + _rc(downstream_restore + extra_dn))
                # The reverse primer is the bottom strand, so the top strand
                # of the amplicon ends with its reverse complement.
                amplicon = fwd + core + _rc(rev)
                hits = enz.search(Seq(amplicon), linear=True)
                if len(hits) != 2:
                    continue
                frags = enz.catalyse(Seq(amplicon), linear=True)
                if len(frags) != 3:
                    continue
                middle = str(frags[1])
                # The released fragment must start with the overhang the
                # vector's upstream end presents, and must carry the rebuilt
                # context and the whole core.
                if not middle.startswith(ov_up + extra_up):
                    continue
                if not middle.endswith(downstream_restore + extra_dn):
                    continue
                if upstream_restore and ov_up + extra_up + upstream_restore \
                        not in middle:
                    continue
                if core not in middle:
                    continue
                plans.append(TailPlan(
                    enzyme=name, alternatives=alternatives_for(name),
                    leader=leader, spacer=spacer,
                    upstream_overhang=ov_up, downstream_overhang=ov_dn,
                    upstream_site_remainder=extra_up,
                    downstream_site_remainder=extra_dn,
                    forward_tail=fwd, reverse_tail=rev,
                    amplicon=amplicon, insert_fragment=middle))
                built = True
                break
            if built:
                break
        if not built:
            n_core = len(enz.search(Seq(core), linear=True))
            reasons.append(
                f"{name} cuts the insert {n_core} time(s)" if n_core else
                f"{name}: no leader/spacer choice gives exactly two sites")

    # Width mismatches are the least informative rejection -- they say nothing
    # about this insert -- so the reason the user reads first is the one that
    # names what actually blocks the design.
    def _informative(r: str) -> int:
        if "cuts the insert" in r:
            return 0
        if "exactly two sites" in r:
            return 1
        return 2
    reasons.sort(key=_informative)

    if not plans:
        return None, reasons
    # Prefer the shortest tails, then the enzyme with the most alternatives,
    # so the user has fallbacks if it is out of stock.
    plans.sort(key=lambda p: (p.added_nt, -len(p.alternatives), p.enzyme))
    return plans[0], reasons
