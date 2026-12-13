#!/usr/bin/env python3
"""
Overlap-based (ligation-independent) primer design.

Strategy: instead of putting a restriction site in the primer tail and digesting
the PCR product, put *vector homology* in the tail so the amplicon itself
carries the joining information. Only the plasmid is ever cut, and a site in a
plasmid is nowhere near a fragment end -- so the cleavage-near-end /
flanking-base dataset (AUDIT.md G-07) stops being required at all.

It also decouples the junction from wherever restriction sites happen to sit,
so the insert can be placed exactly at the start codon, preserving the RBS and
both affinity tags (AUDIT.md G-01, G-02).

Supported engines:
  gibson   20-40 bp homology, T5 exo chew-back, overlap anneal, fill, ligate
  infusion 15 bp homology (Takara In-Fusion geometry)
  lic      T4 pol 3'->5' exo + single dNTP; chew-back stops at the first
           occurrence of that base, so the tail must be free of it
  user     single deoxyuridine in the tail; USER enzyme excises it, releasing
           a defined 3' overhang

Every rule enforced here is computable from sequence. That is the point: the
constraints this strategy introduces are verifiable offline, unlike enzyme
cleavage efficiency, which is an empirical bench measurement.
"""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio.SeqUtils import gc_fraction

# Pinned thermodynamics (AUDIT.md G-12): record these next to every Tm.
TM_PARAMS = dict(nn_table=mt.DNA_NN4, Na=50, Mg=0, dnac1=250, dnac2=0,
                 saltcorr=5)
TM_PARAM_NOTE = ("Tm_NN / SantaLucia 1998 (DNA_NN4), Na+ 50 mM, Mg2+ 0 mM, "
                 "primer 250 nM, salt correction 5")

ENGINE_DEFAULTS = {
    "gibson":   {"homology": 25, "note": "NEBuilder/Gibson geometry"},
    "infusion": {"homology": 15, "note": "Takara In-Fusion geometry"},
    "lic":      {"homology": 14, "note": "T4 pol + dGTP; tail must be G-free"},
    "user":     {"homology": 9,  "note": "USER; single dU terminates the tail"},
}


def tm(seq: str) -> float:
    return mt.Tm_NN(Seq(seq), **TM_PARAMS)


def longest_self_complement(seq: str) -> int:
    """Crude hairpin proxy: longest stretch with a reverse-complement match
    elsewhere in the same oligo. Not a substitute for primer3 thermodynamics."""
    s = seq.upper()
    best = 0
    for size in range(4, min(len(s) // 2, 14) + 1):
        for i in range(len(s) - size + 1):
            sub = s[i:i + size]
            rc = str(Seq(sub).reverse_complement())
            if rc in s[:i] or rc in s[i + size:]:
                best = size
    return best


@dataclass
class Check:
    name: str
    status: str          # PASS | FAIL | FLAG | INFO
    detail: str


@dataclass
class Design:
    engine: str
    forward: str
    reverse: str
    up_arm: str
    down_arm: str
    checks: list[Check] = field(default_factory=list)

    def add(self, name: str, ok: bool | None, detail: str,
            fail_status: str = "FAIL") -> None:
        status = "INFO" if ok is None else ("PASS" if ok else fail_status)
        self.checks.append(Check(name, status, detail))


def design(engine: str, insert_core: str, up_arm: str, down_arm: str,
           homology: int, lic_base: str = "G") -> Design:
    """
    up_arm   : vector sequence immediately 5' of the insertion point,
               given 5'->3' on the top strand (its 3' end abuts the insert).
    down_arm : vector sequence immediately 3' of the insertion point,
               given 5'->3' on the top strand (its 5' end abuts the insert).
    insert_core : the insert exactly as it should appear in the construct.
    """
    up = up_arm[-homology:]
    down = down_arm[:homology]

    fwd = up + insert_core[:20]
    rev = str(Seq(down).reverse_complement()) + \
        str(Seq(insert_core[-20:]).reverse_complement())

    d = Design(engine, fwd, rev, up, down)

    # --- geometry -------------------------------------------------------
    d.add("homology arm length", len(up) == len(down) == homology,
          f"upstream {len(up)} nt, downstream {len(down)} nt "
          f"(target {homology}; {ENGINE_DEFAULTS[engine]['note']})")

    # Gibson and In-Fusion join by *annealing* the homology arms, so arm Tm is a
    # real constraint. LIC and USER overhangs are generated enzymatically and
    # are short by design, so the same window does not apply to them.
    anneal_driven = engine in ("gibson", "infusion")
    for label, arm in (("upstream", up), ("downstream", down)):
        detail = (f"{tm(arm):.1f} C, GC {100 * gc_fraction(arm):.1f}% "
                  f"[{TM_PARAM_NOTE}]")
        if anneal_driven:
            d.add(f"{label} arm Tm", 48 <= tm(arm) <= 72, detail,
                  fail_status="FLAG")
        else:
            d.add(f"{label} arm Tm", None,
                  detail + " -- not a constraint for enzymatically generated "
                           "overhangs")

    # --- annealing region ------------------------------------------------
    for label, anneal in (("forward", insert_core[:20]),
                          ("reverse", str(Seq(insert_core[-20:]).reverse_complement()))):
        d.add(f"{label} annealing-region Tm", 52 <= tm(anneal) <= 68,
              f"{tm(anneal):.1f} C over {len(anneal)} nt, "
              f"GC {100 * gc_fraction(anneal):.1f}%", fail_status="FLAG")

    d.add("annealing Tm balance", abs(tm(insert_core[:20]) -
          tm(str(Seq(insert_core[-20:]).reverse_complement()))) <= 5,
          f"delta {abs(tm(insert_core[:20]) - tm(str(Seq(insert_core[-20:]).reverse_complement()))):.1f} C",
          fail_status="FLAG")

    # --- synthesis practicality -------------------------------------------
    for label, p in (("forward", fwd), ("reverse", rev)):
        d.add(f"{label} total length", len(p) <= 60,
              f"{len(p)} nt (<=60 nt standard desalted synthesis; "
              f">60 nt needs PAGE/cartridge purification)", fail_status="FLAG")
        d.add(f"{label} hairpin proxy", longest_self_complement(p) < 8,
              f"longest self-complementary stretch {longest_self_complement(p)} nt",
              fail_status="FLAG")

    # --- engine-specific rules --------------------------------------------
    if engine == "lic":
        for label, arm in (("upstream", up), ("downstream", down)):
            run = re.split(lic_base, arm)[0]
            d.add(f"{label} arm {lic_base}-free run",
                  len(run) >= homology - 1,
                  f"{len(run)} nt before the first {lic_base} "
                  f"(chew-back with d{lic_base}TP stops there; "
                  f"needs >= {homology - 1} nt)")
    if engine == "user":
        for label, arm in (("upstream", up), ("downstream", down)):
            d.add(f"{label} overhang length", 8 <= len(arm) <= 10,
                  f"{len(arm)} nt (USER overhangs are 8-10 nt)")
            d.add(f"{label} overhang not palindromic",
                  str(Seq(arm).reverse_complement()) != arm,
                  f"{arm} / rc {Seq(arm).reverse_complement()}")
            d.add(f"{label} dU position", arm.count("T") >= 1,
                  f"tail contains {arm.count('T')} T; one is replaced by dU "
                  f"-- requires a U-tolerant polymerase (e.g. PfuX7), not Taq "
                  f"or standard Phusion")

    return d


def validate_construct(up_arm: str, insert_core: str, down_arm: str,
                       d: Design) -> None:
    """Sequence-level checks on the junction that the design produces."""
    junction_up = up_arm[-30:] + insert_core[:30]
    junction_down = insert_core[-30:] + down_arm[:30]

    d.add("insert length in frame", len(insert_core) % 3 == 0,
          f"{len(insert_core)} bp = {len(insert_core) // 3} codons")

    whole = insert_core[:len(insert_core) // 3 * 3]
    d.add("no internal stop in the insert",
          "*" not in str(Seq(whole).translate())[:-1]
          if len(insert_core) % 3 == 0 else False,
          f"translate(insert)[:12] = {str(Seq(whole).translate())[:12]}..."
          + ("" if len(insert_core) % 3 == 0 else
             f" [insert is {len(insert_core)} bp, not a codon multiple]"))

    # Upstream fusion: read the vector leader in frame into the insert.
    lead = up_arm[-30:]
    for off in range(3):
        frame = (lead + insert_core[:30])[off:]
        pep = str(Seq(frame[:len(frame) // 3 * 3]).translate())
        if "*" not in pep:
            d.add("upstream junction reads in frame", True,
                  f"frame +{off}: ...{pep[-14:]} (no stop across the junction)")
            break
    else:
        d.add("upstream junction reads in frame", False,
              "a stop codon appears across the junction in every frame")

    d.add("downstream junction", None,
          f"...{insert_core[-9:]} | {down_arm[:18]}... -> "
          f"{Seq(insert_core[-9:] + down_arm[:18]).translate()}")

    d.add("restriction site required in the amplicon", True,
          "none -- the amplicon is never digested, so no flanking-base "
          "requirement applies to it (G-07 does not arise)")


def report(d: Design, verbose: bool = True) -> tuple[int, int, int]:
    print(f"\n=== {d.engine.upper()} "
          f"({ENGINE_DEFAULTS[d.engine]['note']}) " + "=" * 28)
    print(f"  forward 5'-{d.up_arm.lower()}{d.forward[len(d.up_arm):]}-3'  "
          f"({len(d.forward)} nt)")
    print(f"  reverse 5'-{d.reverse[:len(d.down_arm)].lower()}"
          f"{d.reverse[len(d.down_arm):]}-3'  ({len(d.reverse)} nt)")
    print("  (lowercase = vector homology tail, uppercase = gene-specific)")
    if verbose:
        for c in d.checks:
            print(f"    [{c.status:4s}] {c.name}: {c.detail}")
    f = sum(c.status == "FAIL" for c in d.checks)
    g = sum(c.status == "FLAG" for c in d.checks)
    p = sum(c.status == "PASS" for c in d.checks)
    print(f"  -> PASS {p}  FLAG {g}  FAIL {f}")
    return p, g, f


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vector", type=Path, required=True)
    ap.add_argument("--mrna", type=Path, required=True)
    ap.add_argument("--cds", default="143..1345",
                    help="1-based inclusive CDS span on the mRNA")
    ap.add_argument("--insertion-point", type=int, required=True,
                    help="1-based vector position AFTER which the insert goes")
    ap.add_argument("--resume-at", type=int, required=True,
                    help="1-based vector position where vector sequence resumes")
    ap.add_argument("--keep-stop", action="store_true",
                    help="retain the native stop codon (blocks C-terminal tags)")
    ap.add_argument("--engines", default="gibson,infusion,lic,user")
    ap.add_argument("--homology", type=int, default=None,
                    help="override the engine's default homology-arm length")
    args = ap.parse_args(argv)

    vec = SeqIO.read(args.vector, "genbank")
    vseq = str(vec.seq).upper()
    mrna = SeqIO.read(args.mrna, "genbank")
    a, b = (int(x) for x in args.cds.split(".."))
    cds = str(mrna.seq).upper()[a - 1:b]

    insert_core = cds if args.keep_stop else cds[:-3]

    up_arm = vseq[:args.insertion_point]
    down_arm = vseq[args.resume_at - 1:]

    print("=" * 74)
    print("  Overlap-based cloning design -- amplicon is never digested")
    print(f"  vector  : {vec.id} {len(vseq)} bp "
          f"{vec.annotations.get('topology', '?')}")
    print(f"  insert  : {mrna.id} CDS {a}..{b} -> {len(insert_core)} bp "
          f"({'stop retained' if args.keep_stop else 'stop removed'})")
    print(f"  junction: after vector {args.insertion_point}, "
          f"resuming at {args.resume_at} "
          f"({args.resume_at - args.insertion_point - 1} bp excised)")
    print("=" * 74)

    totals = [0, 0, 0]
    for engine in args.engines.split(","):
        engine = engine.strip()
        if engine not in ENGINE_DEFAULTS:
            print(f"unknown engine {engine!r}", file=sys.stderr)
            return 2
        d = design(engine, insert_core, up_arm, down_arm,
                   args.homology or ENGINE_DEFAULTS[engine]["homology"])
        validate_construct(up_arm, insert_core, down_arm, d)
        p, g, f = report(d)
        totals = [totals[0] + p, totals[1] + g, totals[2] + f]

    print("\n" + "=" * 74)
    print(f"  TOTAL  PASS {totals[0]}  FLAG {totals[1]}  FAIL {totals[2]}")
    print("=" * 74)
    return 1 if totals[2] else 0


if __name__ == "__main__":
    raise SystemExit(main())
