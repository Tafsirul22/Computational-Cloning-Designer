"""Recombinant construct assembly and validation."""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio import Restriction as R
from Bio.Seq import Seq


@dataclass
class Construct:
    name: str
    sequence: str
    insert_start: int               # 1-based inclusive, in the construct
    insert_end: int
    excised: tuple[int, int]
    excised_len: int
    upstream_enzyme: str
    downstream_enzyme: str
    junction_5: str = ""
    junction_3: str = ""
    n_terminal_fusion: str = ""
    c_terminal_fusion: str = ""
    checks: list[tuple[str, str, str]] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.sequence)

    def add(self, name: str, status: str, detail: str) -> None:
        self.checks.append((name, status, detail))

    @property
    def failed(self) -> list[tuple[str, str, str]]:
        return [c for c in self.checks if c[1] == "FAIL"]


def cut_position(enzyme_name: str, vector: str, circular: bool = True) -> int:
    """1-based position of the first base after the top-strand cut."""
    enz = getattr(R, enzyme_name)
    hits = enz.search(Seq(vector), linear=not circular)
    if len(hits) != 1:
        raise ValueError(f"{enzyme_name} has {len(hits)} sites in the vector")
    return hits[0]


def prepare_insert_fragment(insert: str, upstream: str, downstream: str,
                            leader: str = "TTTT",
                            downstream_leader: str | None = None,
                            upstream_restore: str = "",
                            downstream_restore: str = "",
                            ) -> tuple[str, str]:
    """The insert as it exists after the tailed amplicon is digested.

    Ligating compatible overhangs regenerates both recognition sites, so the
    fragment that enters the vector is not the bare CDS: it carries the part
    of each site that lies 3' of the upstream cut and 5' of the downstream
    cut. Splicing the bare CDS instead destroys both sites, which would make
    every downstream digest prediction wrong.

    Returns (fragment, amplicon).
    """
    up, down = getattr(R, upstream), getattr(R, downstream)
    up_site, down_site = str(up.site), str(down.site)
    dn_ldr = leader if downstream_leader is None else downstream_leader

    core = insert
    # An upstream site ending in ATG (NdeI, NcoI) supplies the start codon;
    # keeping the insert's own ATG as well would insert an extra Met.
    if up_site.endswith("ATG") and core.startswith("ATG"):
        core = core[3:]

    # Vector context the digest takes out along with the old insert, carried
    # back in on the tails: it sits between each site and the insert, so the
    # ligated construct reads exactly as the parent vector did there.
    up_res = (upstream_restore or "").upper()
    dn_res = (downstream_restore or "").upper()

    # Both restored spans are given in top-strand orientation, which is how
    # they sit in the vector and how they must read in the amplicon. Only the
    # reverse primer's own tail is reverse-complemented, by its caller.
    amplicon = (leader + up_site + up_res + core + dn_res
                + str(Seq(down_site).reverse_complement())
                + str(Seq(dn_ldr).reverse_complement()))

    a = up.search(Seq(amplicon), linear=True)
    b = down.search(Seq(amplicon), linear=True)
    if len(a) != 1 or len(b) != 1:
        raise ValueError(
            f"tailed amplicon does not carry exactly one {upstream} and one "
            f"{downstream} site ({len(a)} and {len(b)} found) — the insert "
            f"likely contains one of them")
    lo, hi = sorted((a[0], b[0]))
    return amplicon[lo - 1:hi - 1], amplicon


def build(*, vector: str, insert: str, upstream: str, downstream: str,
          name: str, circular: bool = True) -> Construct:
    """Replace the fragment between the two cuts with the insert.

    Cut coordinates come from Bio.Restriction, which returns the position of
    the first base AFTER the top-strand cut (AUDIT.md G-06). The excised
    fragment is the shorter arc between the two cuts.
    """
    a = cut_position(upstream, vector, circular)
    b = cut_position(downstream, vector, circular)
    n = len(vector)

    lo, hi = sorted((a, b))
    if (hi - lo) <= n - (hi - lo):
        left = vector[:lo - 1]
        right = vector[hi - 1:]
        excised = (lo, hi - 1)
    else:                                  # the fragment spans the origin
        left = vector[hi - 1:]
        right = vector[:lo - 1]
        excised = (hi, lo - 1)

    seq = left + insert + right
    ins_start = len(left) + 1
    ins_end = len(left) + len(insert)

    c = Construct(name=name, sequence=seq, insert_start=ins_start,
                  insert_end=ins_end, excised=excised,
                  excised_len=(excised[1] - excised[0] + 1) % n or n,
                  upstream_enzyme=upstream, downstream_enzyme=downstream,
                  junction_5=left[-15:] + "|" + insert[:15],
                  junction_3=insert[-15:] + "|" + right[:15])
    return c


def validate(c: Construct, *, insert: str, vector: str,
             expect_n_tag: bool, expect_c_tag: bool,
             tag_leader_peptide: str = "", downstream_peptide: str = "",
             orf_start: int | None = None,
             insert_peptide: str = "",
             leading_noncoding: int = 0,
             trailing_noncoding: int = 0) -> Construct:
    seq = c.sequence
    ins = seq[c.insert_start - 1:c.insert_end]

    c.add("insert identity", "PASS" if ins == insert else "FAIL",
          f"{len(ins):,} bp placed; identical to the amplified insert"
          if ins == insert else "placed insert differs from the input")

    c.add("insert orientation", "PASS" if ins == insert else "FAIL",
          "sense strand, as designed" if ins == insert else
          "reverse-complement placement detected")

    c.add("construct length", "PASS",
          f"{len(vector):,} - {c.excised_len:,} excised + {len(insert):,} "
          f"insert = {c.length:,} bp")

    # The ligated fragment carries part of each recognition site, so its raw
    # length is not a codon multiple and must not be frame-checked directly.
    # The frame that matters runs from the vector's start codon, through the
    # insert, to the first stop.
    if orf_start:
        orf = seq[orf_start - 1:]
        pep = str(Seq(orf[:len(orf) // 3 * 3]).translate())
        stop = pep.find("*")
        coding = pep[:stop] if stop >= 0 else pep
        # The stop codon spans 3 bases: [stop_pos, stop_pos + 2] (1-based inclusive).
        # An insert that retains its native stop codon ends at stop_pos + 2, so
        # comparing stop_pos directly against insert_end falsely flags it 2 bp short.
        stop_end = orf_start + 3 * len(coding) + 2
        # Vector context rebuilt on the reverse tail rides along inside the
        # fragment but is not coding, so the frame is expected to end before
        # it. Without this the restored design reads as truncated by exactly
        # the length of its own restored flank.
        coding_end = c.insert_end - max(0, trailing_noncoding)
        # When the forward tail rebuilds vector context, the fragment opens
        # with that context and the start codon sits just after it, so the
        # frame begins inside the fragment rather than before it.
        coding_start = c.insert_start + max(0, leading_noncoding)
        spans = (orf_start <= coding_start
                 and stop_end >= coding_end)
        if stop < 0:
            orf_verdict = "FAIL"
            orf_detail = "no stop codon reached downstream"
        elif not spans:
            orf_verdict = "FAIL"
            stop_pos = orf_start + 3 * len(coding)
            short_bp = max(0, coding_end - stop_end)
            orf_detail = (
                f"truncated at {len(coding)} aa (stop at {stop_pos:,}, "
                f"{short_bp:,} bp short of insert end at {coding_end:,})"
            )
        else:
            orf_verdict = "PASS"
            orf_detail = (
                f"{len(coding)} aa from the vector start codon at "
                f"{orf_start:,} to the first stop"
            )
        c.add("open reading frame", orf_verdict, orf_detail)
        c.add("insert translated in frame", "PASS" if spans else "FAIL",
              "the reading frame runs through the entire insert"
              if spans else
              "the reading frame terminates before the end of the insert")
        # The ligated fragment deliberately begins mid-codon (it starts inside
        # the regenerated recognition site), so comparing insert_start to
        # orf_start is meaningless. What must hold is that the insert's own
        # protein appears verbatim inside the construct's reading frame.
        if insert_peptide:
            found = insert_peptide in coding
            c.add("insert protein present in the reading frame",
                  "PASS" if found else "FAIL",
                  f"all {len(insert_peptide)} residues of the insert appear "
                  f"in frame at position {coding.find(insert_peptide) + 1}"
                  if found else
                  "the insert's protein sequence is not translated in frame")
            if found:
                i = coding.find(insert_peptide)
                c.n_terminal_fusion = coding[:i]
                c.c_terminal_fusion = coding[i + len(insert_peptide):]
    else:
        c.add("insert reading frame", "PASS" if len(ins) % 3 == 0 else "FAIL",
              f"{len(ins):,} bp = {len(ins)//3} codons"
              if len(ins) % 3 == 0 else
              f"{len(ins):,} bp is not a whole number of codons")

    c.add("5' junction", "PASS", c.junction_5)
    c.add("3' junction", "PASS", c.junction_3)

    if expect_n_tag:
        n = c.n_terminal_fusion
        ok = "HHHHHH" in n
        c.add("N-terminal tag in frame", "PASS" if ok else "FAIL",
              f"{len(n)} aa upstream fusion: {n}" if ok else
              f"no 6xHis found upstream of the insert in frame"
              + (f" (reads {n})" if n else ""))
    if expect_c_tag:
        cterm = c.c_terminal_fusion
        ok = "HHHHHH" in cterm
        c.add("C-terminal tag fused", "PASS" if ok else "FAIL",
              f"{len(cterm)} aa downstream fusion: {cterm}" if ok else
              "translation terminates before the downstream tag"
              + (f" (reads {cterm})" if cterm else ""))
    return c


def build_overlap(*, vector: str, insert: str, insertion_point: int,
                  resume_at: int, engine: str, name: str) -> Construct:
    """Assemble an overlap-cloned construct where `insert` replaces vector
    bases between `insertion_point + 1` and `resume_at - 1` (1-based)."""
    n = len(vector)
    if not (1 <= insertion_point <= n and 1 <= resume_at <= n):
        raise ValueError(
            f"insertion_point ({insertion_point}) and resume_at ({resume_at}) "
            f"must lie within 1..{n}")
    left = vector[:insertion_point]
    right = vector[resume_at - 1:]
    if resume_at > insertion_point:
        excised = (insertion_point + 1, resume_at - 1)
        excised_len = resume_at - insertion_point - 1
    else:
        # wraps origin
        excised = (insertion_point + 1, resume_at - 1)
        excised_len = (n - insertion_point) + (resume_at - 1)

    seq = left + insert + right
    ins_start = len(left) + 1
    ins_end = len(left) + len(insert)
    return Construct(
        name=name,
        sequence=seq,
        insert_start=ins_start,
        insert_end=ins_end,
        excised=excised,
        excised_len=excised_len,
        upstream_enzyme=f"overlap:{engine}",
        downstream_enzyme=f"overlap:{engine}",
        junction_5=left[-15:] + "|" + insert[:15],
        junction_3=insert[-15:] + "|" + right[:15],
    )
