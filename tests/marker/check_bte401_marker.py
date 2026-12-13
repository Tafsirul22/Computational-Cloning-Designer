#!/usr/bin/env python3
"""
BTE401-T001 marker harness: regression check for the Computational Cloning Designer.

Treats the BTE401 Assignment 03 reference (TMEM43 -> pET-28a-H2A.1, XbaI/XhoI)
as a *test marker*, not as ground truth. Every value the assignment asserts is
recomputed from a real sequence record, and the result is reported as one of:

    PASS   assignment claim reproduced from sequence data
    FAIL   assignment claim contradicted by sequence data
    BLOCK  cannot be decided without an input that is missing
    FLAG   reproduced, but scientifically unsound for the stated goal

Stdlib only. Network is used solely for NCBI E-utilities and only with --fetch.

Usage:
    python check_bte401_marker.py --fetch
    python check_bte401_marker.py --mrna NM_024334.gb --vector pET28a_H2A1.gb
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# ---------------------------------------------------------------------------
# Assignment-asserted values. Nothing here is trusted; each is a hypothesis.
# ---------------------------------------------------------------------------

ASSIGNMENT = {
    "test_id": "BTE401-T001",
    "gene_symbol": "TMEM43",
    "organism": "Homo sapiens",
    "ncbi_gene_id": "79188",
    "ccds": "CCDS2618.1",
    "mrna_accession": "NM_024334",          # resolved, not stated in assignment
    "cds_coordinates": (143, 1345),
    "cds_length_bp": 1203,
    "forward_primer": "ATGGCCGCGAATTATTCCAG",
    "reverse_primer": "TCACTCCAACTTTTTGGCTGG",
    "forward_enzyme": ("XbaI", "TCTAGA"),
    "reverse_enzyme": ("XhoI", "CTCGAG"),
    "deletion_interval": (5070, 5462),
    "host": "Escherichia coli DH5-alpha",
    "selection": "kanamycin",
}

STANDARD_CODON_TABLE = {}
_BASES = "TCAG"
_AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_i = 0
for _a in _BASES:
    for _b in _BASES:
        for _c in _BASES:
            STANDARD_CODON_TABLE[_a + _b + _c] = _AAS[_i]
            _i += 1

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate(seq: str) -> str:
    return "".join(
        STANDARD_CODON_TABLE.get(seq[i:i + 3], "X")
        for i in range(0, len(seq) - len(seq) % 3, 3)
    )


def gc_percent(seq: str) -> float:
    s = seq.upper()
    return 100.0 * (s.count("G") + s.count("C")) / len(s) if s else 0.0


def find_all(pattern: str, seq: str) -> list[int]:
    """1-based start positions of every (overlapping) match."""
    return [m.start() + 1 for m in re.finditer("(?=" + pattern + ")", seq)]


# ---------------------------------------------------------------------------
# Minimal GenBank reader. Deliberately dependency-free so the marker harness
# can run in CI before Biopython is installed; the application itself must use
# Bio.SeqIO, and test_parser_parity.py asserts the two agree.
# ---------------------------------------------------------------------------

@dataclass
class Record:
    accession: str = ""
    version: str = ""
    length: int = 0
    topology: str = ""
    organism: str = ""
    sequence: str = ""
    features: list[dict] = field(default_factory=list)
    source_path: str = ""

    @property
    def checksum(self) -> str:
        return "sha256:" + hashlib.sha256(self.sequence.encode()).hexdigest()[:16]


def parse_genbank(text: str, source: str = "") -> Record:
    rec = Record(source_path=source)
    m = re.search(r"^LOCUS\s+(\S+)\s+(\d+)\s+bp.*?(circular|linear)?\s*\w*\s*\d*-?\w*-?\d*\s*$",
                  text, re.M)
    if m:
        rec.accession = m.group(1)
        rec.length = int(m.group(2))
        rec.topology = m.group(3) or "unspecified"
    v = re.search(r"^VERSION\s+(\S+)", text, re.M)
    if v:
        rec.version = v.group(1)
    o = re.search(r"^\s+ORGANISM\s+(.+)$", text, re.M)
    if o:
        rec.organism = o.group(1).strip()

    if "ORIGIN" in text:
        rec.sequence = "".join(re.findall(r"[acgtnACGTN]+",
                                          text.split("ORIGIN", 1)[1])).upper()

    feat_block = re.search(r"^FEATURES.*?\n(.*?)^(?:ORIGIN|CONTIG|//)", text,
                           re.M | re.S)
    if feat_block:
        cur = None
        last_key = None
        for line in feat_block.group(1).splitlines():
            if re.match(r"^ {5}\S", line):
                if cur:
                    cur["qualifiers"] = {k: v.strip('"')
                                         for k, v in cur["qualifiers"].items()}
                    rec.features.append(cur)
                kind, loc = line[5:].split(None, 1)
                cur = {"type": kind, "location": loc.strip(), "qualifiers": {}}
                last_key = None
            elif cur is not None and line.strip().startswith("/"):
                key, _, val = line.strip().lstrip("/").partition("=")
                cur["qualifiers"][key] = val
                last_key = key
            elif cur is not None and last_key is not None and line.strip():
                # Continuation of a wrapped qualifier value (e.g. /translation).
                joiner = "" if last_key == "translation" else " "
                cur["qualifiers"][last_key] += joiner + line.strip()
        if cur:
            cur["qualifiers"] = {k: v.strip('"')
                                 for k, v in cur["qualifiers"].items()}
            rec.features.append(cur)
    return rec


def simple_span(location: str) -> tuple[int, int] | None:
    m = re.search(r"(\d+)\.\.(\d+)", location)
    return (int(m.group(1)), int(m.group(2))) if m else None


def fetch_ncbi(accession: str, out: Path, tool: str = "ccd-marker-harness") -> Path:
    """Fetch a GenBank record. NCBI asks for tool= and, for sustained use, an
    API key; see AUDIT.md G-13. No personal identifiers are sent."""
    url = (f"{EUTILS}?db=nuccore&id={accession}"
           f"&rettype=gb&retmode=text&tool={tool}")
    with urllib.request.urlopen(url, timeout=60) as resp:  # noqa: S310
        data = resp.read()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)
    return out


# ---------------------------------------------------------------------------
# Result collection
# ---------------------------------------------------------------------------

class Results:
    SYMBOL = {"PASS": "[PASS ]", "FAIL": "[FAIL ]",
              "BLOCK": "[BLOCK]", "FLAG": "[FLAG ]"}

    def __init__(self) -> None:
        self.rows: list[dict] = []

    def add(self, check: str, status: str, claimed, computed, note: str = "") -> None:
        self.rows.append({"check": check, "status": status,
                          "assignment_claim": claimed, "computed": computed,
                          "note": note})
        print(f"{self.SYMBOL[status]} {check}")
        if claimed is not None:
            print(f"         claimed : {claimed}")
        print(f"         computed: {computed}")
        if note:
            print(f"         note    : {note}")

    def counts(self) -> dict[str, int]:
        out = {k: 0 for k in self.SYMBOL}
        for r in self.rows:
            out[r["status"]] += 1
        return out


# ---------------------------------------------------------------------------
# Insert-side checks (no vector required)
# ---------------------------------------------------------------------------

def check_insert(mrna: Record, res: Results) -> str:
    a = ASSIGNMENT

    res.add("ORGANISM: record organism matches assignment",
            "PASS" if a["organism"].lower() in mrna.organism.lower() else "FAIL",
            a["organism"], mrna.organism or "(not parsed)")

    cds_feat = next((f for f in mrna.features
                     if f["type"] == "CDS" and simple_span(f["location"])), None)
    if cds_feat is None:
        res.add("CDS: annotated coding region present", "BLOCK",
                f"{a['cds_coordinates'][0]}..{a['cds_coordinates'][1]}",
                "no simple CDS feature parsed",
                "Record may use join()/complement(); needs the full location parser.")
        return ""

    start, end = simple_span(cds_feat["location"])
    res.add("CDS COORDINATES: annotated span",
            "PASS" if (start, end) == a["cds_coordinates"] else "FAIL",
            f"{a['cds_coordinates'][0]}..{a['cds_coordinates'][1]}",
            f"{start}..{end} in {mrna.version or mrna.accession}",
            "Coordinates are 1-based inclusive on the mRNA, not the gene.")

    cds = mrna.sequence[start - 1:end]

    res.add("CDS LENGTH: recomputed from the record",
            "PASS" if len(cds) == a["cds_length_bp"] else "FAIL",
            f"{a['cds_length_bp']} bp", f"{len(cds)} bp")

    res.add("CDS BOUNDARIES: start and stop codons",
            "PASS" if cds[:3] == "ATG" and cds[-3:] in ("TAA", "TAG", "TGA") else "FAIL",
            "ATG ... stop", f"{cds[:3]} ... {cds[-3:]}")

    prot = translate(cds)
    body, terminal = prot[:-1], prot[-1:]
    ref_prot = cds_feat["qualifiers"].get("translation", "").replace(" ", "")
    if ref_prot:
        res.add("TRANSLATION: matches the annotated protein",
                "PASS" if body == ref_prot else "FAIL",
                f"{len(ref_prot)} aa (RefSeq)",
                f"{len(body)} aa translated, identical={body == ref_prot}")
    res.add("INTERNAL STOPS: none inside the reading frame",
            "PASS" if "*" not in body and terminal == "*" else "FAIL",
            "none", f"{body.count('*')} internal, terminal={terminal!r}")

    res.add("CDS COMPOSITION", "PASS", None,
            f"GC {gc_percent(cds):.1f}%, ambiguous bases "
            f"{sum(cds.count(b) for b in 'NRYKMSWBDHV')}")

    # --- enzyme sites inside the insert -----------------------------------
    for label, (name, site) in (("forward", a["forward_enzyme"]),
                                ("reverse", a["reverse_enzyme"])):
        hits = find_all(site, cds)
        res.add(f"INTERNAL SITES: {name} ({site}) in the insert",
                "PASS" if not hits else "FAIL",
                "no internal site", f"{len(hits)} site(s) {hits}",
                "" if not hits else "Enzyme must be rejected for this strategy (N002).")

    # --- primers -----------------------------------------------------------
    fwd, rev = a["forward_primer"], a["reverse_primer"]
    f_pos = cds.find(fwd)
    r_pos = cds.find(revcomp(rev))

    res.add("PRIMER F: anneals at the CDS 5' terminus",
            "PASS" if f_pos == 0 else "FAIL",
            "CDS position 1",
            f"position {f_pos + 1 if f_pos >= 0 else 'not found'}, "
            f"{len(fwd)} nt, GC {gc_percent(fwd):.1f}%")

    r_ok = r_pos >= 0 and r_pos + len(rev) == len(cds)
    res.add("PRIMER R: reverse-complement anneals at the CDS 3' terminus",
            "PASS" if r_ok else "FAIL",
            "CDS 3' end, reported 5'->3'",
            f"target {r_pos + 1 if r_pos >= 0 else '?'}..{r_pos + len(rev) if r_pos >= 0 else '?'}"
            f" of {len(cds)}, {len(rev)} nt, GC {gc_percent(rev):.1f}%")

    res.add("ORIENTATION TRAP: R is not the forward-strand sequence",
            "PASS" if cds.find(rev) == -1 else "FAIL",
            "reverse primer in reverse orientation",
            "reverse primer does not occur on the coding strand"
            if cds.find(rev) == -1 else "reverse primer matches the coding strand (N005)")

    res.add("AMPLICON: gene-specific product length",
            "PASS", None,
            f"{len(cds)} bp core; "
            f"+{len(a['forward_enzyme'][1])}+{len(a['reverse_enzyme'][1])} bp sites "
            f"+ 2x leader (undetermined, see G-07)")

    # Stop codon carried by the reverse primer -> no C-terminal fusion possible
    carries_stop = revcomp(rev[:3]) in ("TAA", "TAG", "TGA")
    res.add("TAG STRATEGY: reverse primer retains the native stop codon",
            "FLAG" if carries_stop else "PASS",
            "not stated in the assignment",
            f"primer 5' {rev[:3]} = revcomp({revcomp(rev[:3])}) -> native stop retained",
            "Translation terminates at the insert; any vector-encoded C-terminal "
            "tag downstream of the cloning site is NOT fused. Must be reconciled "
            "with the stated expression goal.")

    # Dam/Dcm sensitivity of the engineered junction, from sequence context
    for label, (name, site), primer in (("F", a["forward_enzyme"], fwd),
                                        ("R", a["reverse_enzyme"], rev)):
        junction = site + primer[:6]
        res.add(f"METHYLATION: {name} site context created by primer {label}",
                "FLAG" if "GATC" in junction or "CCAGG" in junction
                or "CCTGG" in junction else "PASS",
                None, f"engineered context {junction}",
                "Overlaps a Dam/Dcm target; cleavage may be blocked in a dam+/dcm+ "
                "host such as DH5-alpha." if ("GATC" in junction or "CCAGG" in junction
                                              or "CCTGG" in junction) else
                "No Dam (GATC) or Dcm (CCWGG) overlap at this junction.")

    return cds


# ---------------------------------------------------------------------------
# Vector-side checks. These are the ones the plan calls blocking.
# ---------------------------------------------------------------------------

def check_vector(vector: Record | None, cds: str, res: Results) -> None:
    a = ASSIGNMENT

    if vector is None:
        for name in ("VECTOR IDENTITY", "SITE UNIQUENESS", "DELETION INTERVAL",
                     "RBS RETENTION", "READING FRAME", "FINAL CONSTRUCT LENGTH"):
            res.add(name, "BLOCK", "pET-28a derivative containing human H2A.1",
                    "no vector sequence supplied",
                    "N003: assembly must not be reported as simulated.")
        return

    seq = vector.sequence
    circular = vector.topology == "circular"
    res.add("VECTOR IDENTITY", "PASS", None,
            f"{vector.accession} {vector.version} | {len(seq)} bp | "
            f"{vector.topology} | {vector.checksum}",
            "" if circular else
            "Topology not declared circular: sites spanning the origin will be "
            "missed and fragment sizes will be wrong (G-05).")

    # Circular-aware site search: scan seq + seq[:k-1]
    def sites_circular(site: str) -> list[int]:
        extended = seq + (seq[:len(site) - 1] if circular else "")
        return [p if p <= len(seq) else p - len(seq)
                for p in find_all(site, extended)]

    positions: dict[str, list[int]] = {}
    for name, site in (a["forward_enzyme"], a["reverse_enzyme"]):
        pos = sites_circular(site)
        positions[name] = pos
        res.add(f"SITE UNIQUENESS: {name} ({site}) in the vector",
                "PASS" if len(pos) == 1 else "FAIL",
                "unique site at the insertion region",
                f"{len(pos)} site(s) at {pos}",
                "" if len(pos) == 1 else
                "Multiple or absent sites: backbone would be cut outside the MCS.")

    # Translation-initiation elements between the upstream site and the insert
    f_name = a["forward_enzyme"][0]
    if len(positions.get(f_name, [])) == 1:
        cut = positions[f_name][0]
        window = seq[cut:cut + 120]
        sd = [m for pat in ("AAGGAG", "AGGAGA", "AGGAGG", "GGAGG")
              for m in find_all(pat, window)]
        atg = find_all("ATG", window)
        res.add("RBS RETENTION: Shine-Dalgarno between the upstream cut and the insert",
                "FLAG" if sd else "PASS",
                "assignment states the RBS is removed with the H2A.1 insert",
                f"SD-like motif(s) at +{sorted(set(sd))} and ATG at +{atg[:3]} "
                f"downstream of the {f_name} cut",
                "The ribosome binding site lies DOWNSTREAM of the upstream cut, so "
                "digesting here excises it. The insert supplies none, so the "
                "construct has no translation-initiation signal. A synthetic RBS "
                "must be engineered into the forward primer tail, or an enzyme "
                "downstream of the RBS (e.g. NdeI/NcoI) must be used instead."
                if sd else "No SD-like motif found in the excised window.")

    # Does the reported deletion interval agree with the stated enzyme pair?
    d_start, d_end = a["deletion_interval"]
    d_len = d_end - d_start + 1
    cuts = sorted(p for pos in positions.values() for p in pos)
    nearest = min((abs(c - d_start) for c in cuts), default=None)
    res.add("DELETION INTERVAL: reported span vs actual cut positions",
            "PASS" if nearest is not None and nearest <= 6 else "FAIL",
            f"{d_start}..{d_end} ({d_len} bp)",
            f"nearest {f_name}/{a['reverse_enzyme'][0]} cut is {nearest} bp from "
            f"{d_start}; cuts at {cuts}" if nearest is not None else "no cuts found",
            "A deletion produced by this enzyme pair must begin at a cut position. "
            "A mismatch means the reported interval describes the previous insert's "
            "own boundaries, not the fragment this digest removes.")

    res.add("DELETION LENGTH: consistent with a histone H2A type 1 CDS",
            "PASS" if d_len % 3 == 0 else "FAIL",
            f"{d_len} bp",
            f"{d_len} bp = {d_len // 3} codons "
            f"({d_len // 3 - 1} aa + stop)" if d_len % 3 == 0 else
            f"{d_len} bp is not a whole number of codons",
            "Length consistency is necessary but not sufficient: identity of the "
            "removed fragment must be established by alignment to a referenced "
            "H2A accession, never by the feature label alone (G-09).")

    # Final construct length, computed not asserted
    if all(len(positions.get(n, [])) == 1 for n, _ in
           (a["forward_enzyme"], a["reverse_enzyme"])):
        p1 = positions[a["forward_enzyme"][0]][0]
        p2 = positions[a["reverse_enzyme"][0]][0]
        lo, hi = sorted((p1, p2))
        excised = hi - lo
        res.add("FINAL CONSTRUCT LENGTH", "PASS", None,
                f"{len(seq)} - {excised} excised + {len(cds)} insert "
                f"(+ tails) ~= {len(seq) - excised + len(cds)} bp",
                "Approximate: exact value depends on cut offsets within each "
                "recognition sequence and on the primer tails actually used.")


# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mrna", type=Path, help="GenBank file for the mRNA/CDS source")
    p.add_argument("--vector", type=Path, help="GenBank file for the exact vector")
    p.add_argument("--fetch", action="store_true",
                   help="retrieve the mRNA record from NCBI into fixtures/")
    p.add_argument("--fixtures", type=Path,
                   default=Path(__file__).parent / "fixtures")
    p.add_argument("--json", type=Path, help="write the result table as JSON")
    args = p.parse_args(argv)

    mrna_path = args.mrna
    if args.fetch and mrna_path is None:
        acc = ASSIGNMENT["mrna_accession"]
        mrna_path = args.fixtures / f"{acc}.gb"
        if not mrna_path.exists():
            print(f"Fetching {acc} from NCBI ...")
            fetch_ncbi(acc, mrna_path)
    if mrna_path is None or not mrna_path.exists():
        print("No mRNA record. Pass --mrna <file.gb> or --fetch.", file=sys.stderr)
        return 2

    mrna = parse_genbank(mrna_path.read_text(encoding="utf-8", errors="replace"),
                         str(mrna_path))
    vector = None
    if args.vector and args.vector.exists():
        vector = parse_genbank(args.vector.read_text(encoding="utf-8",
                                                     errors="replace"),
                               str(args.vector))

    print("=" * 78)
    print(f"  {ASSIGNMENT['test_id']} marker harness")
    print(f"  mRNA source : {mrna.version or mrna.accession}  ({mrna_path})")
    print(f"  vector      : {args.vector if vector else 'NOT SUPPLIED'}")
    print(f"  run at      : {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
    print("=" * 78)

    res = Results()
    print("\n--- INSERT SIDE " + "-" * 61)
    cds = check_insert(mrna, res)
    print("\n--- VECTOR SIDE " + "-" * 61)
    check_vector(vector, cds, res)

    c = res.counts()
    print("\n" + "=" * 78)
    print(f"  PASS {c['PASS']}   FAIL {c['FAIL']}   "
          f"BLOCK {c['BLOCK']}   FLAG {c['FLAG']}")
    print("  FLAG = reproduced from sequence but unsound for the stated goal.")
    print("  BLOCK = undecidable without a missing input; never report as simulated.")
    print("=" * 78)

    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(
            {"test_id": ASSIGNMENT["test_id"],
             "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
             "mrna_record": mrna.version or mrna.accession,
             "mrna_checksum": mrna.checksum,
             "vector_record": (vector.version or vector.accession) if vector else None,
             "vector_checksum": vector.checksum if vector else None,
             "summary": c, "checks": res.rows}, indent=2), encoding="utf-8")
        print(f"Wrote {args.json}")

    return 1 if c["FAIL"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
