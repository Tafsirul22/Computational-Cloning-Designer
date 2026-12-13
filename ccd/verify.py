"""Verification predictions: diagnostic digest, colony PCR, Sanger coverage.

Everything here is an in-silico prediction and is labelled as such in every
output. None of it is evidence that a bench experiment succeeded.
"""

from __future__ import annotations

from Bio import Restriction as R
from Bio.Seq import Seq

SANGER_READ = 800          # usable bases per read, conservative
SANGER_DEAD_ZONE = 50      # unreadable bases immediately after the primer


def digest_fragments(sequence: str, enzymes: list[str],
                     circular: bool = True) -> list[int]:
    """Fragment sizes in bp, largest first."""
    cuts: list[int] = []
    for name in enzymes:
        enz = getattr(R, name, None)
        if enz is None:
            continue
        cuts.extend(enz.search(Seq(sequence), linear=not circular))
    n = len(sequence)
    if not cuts:
        return [n]
    cuts = sorted(set(cuts))
    if circular:
        frags = [(cuts[i + 1] - cuts[i]) for i in range(len(cuts) - 1)]
        frags.append(n - cuts[-1] + cuts[0])
    else:
        frags = [cuts[0]] + [cuts[i + 1] - cuts[i]
                             for i in range(len(cuts) - 1)]
        frags.append(n - cuts[-1])
    return sorted((f for f in frags if f > 0), reverse=True)


def colony_pcr(construct: str, insert_start: int, insert_end: int,
               vector_fwd_offset: int = 150,
               vector_rev_offset: int = 150) -> list[dict]:
    """Screening predictions. A vector-anchored primer plus an insert-anchored
    primer reports orientation; two vector-anchored primers report size only."""
    ins_len = insert_end - insert_start + 1
    rows = [
        {"scheme": "vector forward + vector reverse",
         "reports": "insert presence and size",
         "recombinant_bp": vector_fwd_offset + ins_len + vector_rev_offset,
         "empty_vector_bp": vector_fwd_offset + vector_rev_offset,
         "limitation": "size only; does not confirm sequence or orientation"},
        {"scheme": "vector forward + insert reverse",
         "reports": "insert presence and orientation",
         "recombinant_bp": vector_fwd_offset + ins_len,
         "empty_vector_bp": 0,
         "limitation": "no product from empty vector or reversed insert"},
        {"scheme": "insert forward + vector reverse",
         "reports": "insert presence and orientation",
         "recombinant_bp": ins_len + vector_rev_offset,
         "empty_vector_bp": 0,
         "limitation": "no product from empty vector or reversed insert"},
    ]
    return rows


def sanger_plan(construct_len: int, insert_start: int, insert_end: int,
                primer_positions: list[tuple[str, int, int]]
                ) -> tuple[list[tuple[str, int, int, int]], int]:
    """primer_positions: (name, 1-based anneal position, direction +1/-1).

    Returns (name, start, end, direction) per read and the number of
    uncovered insert bases. Direction is carried through because a read is
    drawn as an arrow: a reverse read starting downstream and reading back
    towards the insert points left, and dropping that makes the figure say
    the opposite of what the plan is."""
    reads: list[tuple[str, int, int, int]] = []
    for name, pos, direction in primer_positions:
        if direction > 0:
            a = pos + SANGER_DEAD_ZONE
            b = min(construct_len, pos + SANGER_READ)
        else:
            a = max(1, pos - SANGER_READ)
            b = pos - SANGER_DEAD_ZONE
        if b > a:
            reads.append((name, a, b, 1 if direction > 0 else -1))

    covered = [False] * (insert_end - insert_start + 1)
    for _, a, b, _d in reads:
        for i in range(max(a, insert_start), min(b, insert_end) + 1):
            covered[i - insert_start] = True
    return reads, covered.count(False)


def verification_table(digest_rows, pcr_rows, uncovered: int) -> list[dict]:
    """The assignment's verification-strategy table: what each method shows
    and what it cannot show."""
    return [
        {"method": "Colony PCR",
         "purpose": "screen transformants for the intended insert",
         "expected evidence": "; ".join(
             f"{r['scheme']}: {r['recombinant_bp']:,} bp"
             for r in pcr_rows),
         "limitation": "does not establish the insert sequence or exclude "
                       "point mutations"},
        {"method": "Diagnostic restriction digest",
         "purpose": "confirm construct architecture and fragment sizes",
         "expected evidence": ", ".join(f"{f:,} bp" for f in digest_rows),
         "limitation": "approximate sizes on a gel do not confirm the exact "
                       "nucleotide sequence"},
        {"method": "Sanger sequencing",
         "purpose": "read the insert and both junctions",
         "expected evidence": ("predicted reads cover the entire insert"
                               if uncovered == 0 else
                               f"{uncovered:,} bp of the insert predicted "
                               f"uncovered by the planned primers"),
         "limitation": "coverage depends on primer placement and read "
                       "quality; both junctions must be read"},
    ]
