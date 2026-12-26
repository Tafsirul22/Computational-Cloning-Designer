"""Run the escalation ladder over a whole CDS set and report which rung
resolved each gene.

Usage:
    python tools/stress_ladder.py VECTOR.gb CDS.fa [limit]

CDS.fa is a nucleotide FASTA of coding sequences -- for example the
`cds.all.fa` set Ensembl publishes per genome. Genes that are not clean
coding sequences (no ATG start, length not a multiple of three, an internal
stop) are skipped and counted, because a cloning design for them would be
meaningless rather than merely hard.

This exists because four hand-picked genes are not evidence. Run against the
4,239 CDSs of E. coli K-12 MG1655 (ASM584v2), 3,729 of which are usable,
every gene was resolved: 99.5% by a conventional pair, 0.5% needing Type IIS
tails, none needing domestication and none failing.

One caveat on reading the output: the vector-side analysis the pipeline uses
includes protected regions the GenBank file does not annotate -- notably any
existing insert, found as a bare ORF. Recomputing it from the record alone
leaves that out and makes the ladder look far more capable than it is, so the
real set is captured from one genuine pipeline run below.
"""
import argparse
import pickle, sys, time, json
from pathlib import Path
sys.path.insert(0, ".")
from Bio import SeqIO
from Bio import Restriction as R
from Bio.Seq import Seq
from ccd import enzymes, goldengate, domesticate
from ccd.pipeline import _protected, _cassette_window

_ap = argparse.ArgumentParser(description=__doc__)
_ap.add_argument("vector", help="annotated vector GenBank file")
_ap.add_argument("cds", help="nucleotide FASTA of coding sequences")
_ap.add_argument("limit", nargs="?", type=int, default=0,
                 help="only the first N usable genes (0 = all)")
_ap.add_argument("--out", default="stress_result.json")
ARGS = _ap.parse_args()
VECTOR_FILE = ARGS.vector
SCR = Path(ARGS.out).resolve().parent
vec = SeqIO.read(VECTOR_FILE, "genbank")
vseq = str(vec.seq).upper()
window = _cassette_window(vec)

# The pipeline adds protected entries the vector file does not annotate --
# notably the existing insert it is about to replace, found as a bare ORF.
# Recomputing `protected` from the record alone leaves that out, which makes
# the ladder look far more capable than it is: with the entry, CFTR has no
# conventional pair; without it, thirteen. So the real set is captured from
# one genuine pipeline run and reused, since it is vector-derived and does
# not depend on the insert.
def _real_protected():
    import ccd.enzymes as _E
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
    from ccd.inputs import CloningRequest
    from ccd.pipeline import run as _run
    grab = {}
    orig = _E.rank_pairs
    def spy(insert, vector, **kw):
        if insert and "p" not in grab:
            grab["p"] = kw["protected"]
        return orig(insert, vector, **kw)
    _E.rank_pairs = spy
    probe = "ATG" + "GCA" * 80 + "TAA"
    rec = SeqRecord(Seq(probe), id="P", name="P", description="P",
                    annotations={"molecule_type": "DNA", "organism": "x"})
    rec.features.append(SeqFeature(FeatureLocation(0, len(probe)), type="CDS",
                                   qualifiers={"gene": ["P"], "label": ["P"]}))
    gb = SCR / "probe.gb"
    SeqIO.write(rec, str(gb), "genbank")
    try:
        _run(CloningRequest(
            project_name="probe", gene_symbol="P", organism="x",
            accession=str(gb), vector_name="v",
            vector_file=VECTOR_FILE,
            strategy="restriction", keep_native_stop=True,
            outdir=str(SCR / "_probe_out")), progress=lambda *a, **k: None)
    finally:
        _E.rank_pairs = orig
    return grab["p"]

protected = _real_protected()
print(f"protected entries: {len(protected)} "
      f"(recomputed alone would give {len(_protected(vec))})", flush=True)

# vector-side analysis is identical for every insert -- compute once
vec_pairs, _ = enzymes.rank_pairs("", vseq, protected=protected,
                                  vector_len=len(vseq), window=window, restore_budget=60)
VEC_OK = [p for p in vec_pairs if p.passed]
FOUR = tuple(n for n in goldengate.type_iis_enzymes())

# Read and filter the CDS set here, so the script needs no prepared pickle.
genes, skipped = [], {"frame": 0, "no_ATG": 0, "no_stop": 0,
                      "internal_stop": 0, "too_short": 0}
for _r in SeqIO.parse(ARGS.cds, "fasta"):
    _s = str(_r.seq).upper()
    if len(_s) % 3:
        skipped["frame"] += 1; continue
    if not _s.startswith("ATG"):
        skipped["no_ATG"] += 1; continue
    _p = str(Seq(_s).translate())
    if not _p.endswith("*"):
        skipped["no_stop"] += 1; continue
    if "*" in _p[:-1]:
        skipped["internal_stop"] += 1; continue
    if len(_s) < 150:
        skipped["too_short"] += 1; continue
    genes.append((_r.id, _s))
print(f"usable CDSs: {len(genes)}   skipped: {skipped}", flush=True)
if ARGS.limit:
    genes = genes[:ARGS.limit]
if not genes:
    raise SystemExit("no usable coding sequences in " + ARGS.cds)

counts = {"restriction": 0, "type_iis": 0, "type_iis_domesticated": 0,
          "FAILED": 0}
failures, rows = [], []
t0 = time.time()
for i, (gid, cds) in enumerate(genes, 1):
    rung = None
    # rung 1-2: a conventional pair absent from the insert
    pairs, _ = enzymes.rank_pairs(cds, vseq, protected=protected,
                                  vector_len=len(vseq), window=window, restore_budget=60)
    if any(p.passed for p in pairs):
        rung = "restriction"
    else:
        # rung 3: Type IIS tails, vector opened conventionally
        for cand in VEC_OK:
            plan, _ = goldengate.design_tails(cds, cand.upstream,
                                              cand.downstream)
            if plan is not None:
                rung = "type_iis"; break
        if rung is None:
            # rung 4: domesticate
            for cand in VEC_OK:
                ov_u, ov_d, bad = goldengate.vector_end_overhangs(
                    cand.upstream, cand.downstream)
                if bad or len({len(ov_u), len(ov_d)}) != 1:
                    continue
                pool = tuple(n for n in FOUR
                             if goldengate.overhang_len(n) == len(ov_u))
                d, _ = domesticate.cheapest(cds, pool)
                if d is None:
                    continue
                plan, _ = goldengate.design_tails(d.sequence, cand.upstream,
                                                 cand.downstream)
                if plan is not None:
                    rung = "type_iis_domesticated"; break
    if rung is None:
        rung = "FAILED"
        failures.append({"id": gid, "len": len(cds)})
    counts[rung] += 1
    rows.append({"id": gid, "len": len(cds), "rung": rung})
    if i % 250 == 0:
        el = time.time() - t0
        print(f"  {i}/{len(genes)}  {el:.0f}s  "
              f"({el/i:.2f} s/gene)  {counts}", flush=True)

el = time.time() - t0
print(f"\n=== {len(genes)} genes in {el/60:.1f} min ===")
for k, v in counts.items():
    print(f"  {k:<24} {v:>5}  {100*v/len(genes):5.1f}%")
json.dump({"counts": counts, "skipped": skipped, "failures": failures,
           "rows": rows}, open(ARGS.out, "w"), indent=1)
print(f"written: {ARGS.out}")
if failures:
    print(f"\nfirst failures: {failures[:8]}")
