# Computational Cloning Designer

A local-first tool that takes a target gene and a plasmid sequence and produces a
traceable, sequence-level cloning design: CDS retrieval and QC, restriction and
primer analysis, in-silico assembly, and a report with full provenance.

It is a **design and documentation system**. It models the design, not the
experiment: it performs no laboratory work and makes no prediction of
experimental outcomes. Computed results and proposed laboratory steps are
labelled as such throughout, and nothing in its output should be read as
evidence that an experiment was performed.

## Status

Working end-to-end designer (`ccd/`, v0.2.0) plus the marker harness that keeps
it honest. See [AUDIT.md](AUDIT.md) for the audit of the development plan and
the gap register that drives the build order.

## See the output first

[**examples/**](examples/README.md) holds three complete runs, committed in
full: every figure, every table, the sequences and the reports. Nothing to
install — the gallery shows exactly what a package contains.

| Run | Target | Outcome |
|---|---|---|
| `BTE401_TMEM43_corrected` | TMEM43 → pET-28a(+) derivative | `NdeI + XhoI` chosen unaided, 6,493 bp construct |
| `BTE401_TMEM43_cloning` | the same design with `XbaI + XhoI` requested | **rejected** — the digest removes the ribosome binding site |
| `TP53_pET28a` | TP53 → pET-28a(+) derivative | `NdeI + XhoI` chosen unaided, 6,472 bp construct |

## Run it

```powershell
python run_designer.py
```

It asks for the gene, accession, vector and cloning intent, then writes one zip
containing the report, every figure as 300 dpi PNG and SVG, the tables as CSV,
the sequences as FASTA and a checksummed manifest.

Two stored configurations run without prompting:

```powershell
python run_designer.py --preset bte401-corrected
```

```powershell
python run_designer.py --preset bte401
```

`--config run.json` replays a saved request; `request.json` is written into
every package, so any run can be reproduced exactly.

### What a package contains

| Path | Contents |
|---|---|
| `*_report.docx` | the report: gene identification, insert and primer design, enzyme selection, cloning approach, construction, amplification, verification as recommended laboratory work, limitations, references and provenance |
| `figures/` | restriction map, primer map, enzyme-score chart, annotated vector before and after, expression cassette with reading frame — PNG at 300 dpi and SVG |
| `tables/` | gene identification, 5 forward and 5 reverse primer candidates with full thermodynamics, primer pairings, ranked enzyme pairs, enzyme properties, construct validation, vector features, provenance |
| `sequences/` | CDS, translated protein, tailed amplicon, recombinant plasmid |
| `input/` | the retrieved record and the exact request that produced the run |
| `MANIFEST.csv` | every file with a SHA-256 prefix |

### The enzyme scoring model

Hard filters run before any ranking, and a pair that fails one is never
recommended whatever it scores: it must not cut the insert, must cut the vector
exactly once, must leave ends incompatible with its partner, must not excise a
protected vector feature, must lie inside the inferred expression cassette, and
must be ordered so the insert goes in facing the promoter. Survivors are scored
out of 100 on vector context, directionality, frame and tag compatibility,
overhang quality, availability and insert margin. The weights and the formula
are printed in the report.

On the BTE401 marker case the engine derives **NdeI + XhoI** on its own and
rejects the assignment's XbaI + XhoI because the digest removes the ribosome
binding site — the finding recorded by hand as G-01 in AUDIT.md.

## The marker harness

`tests/marker/check_bte401_marker.py` is the project's scientific regression
test. It replays the BTE401 Assignment 03 reference design (TMEM43 →
pET-28a-H2A.1, XbaI/XhoI) and recomputes every value the assignment asserts from
a real sequence record, reporting each as:

| State | Meaning |
|---|---|
| `PASS` | the claim is reproduced from sequence data |
| `FAIL` | the claim is contradicted by sequence data |
| `BLOCK` | undecidable without an input that is missing — never report as simulated |
| `FLAG` | reproduced, but scientifically unsound for the stated goal |

The reference design is a **dual fixture**: a correct implementation must pass
the insert-side checks and must fail or flag the vector-side ones. A build in
which it passes cleanly is a regression — see AUDIT.md §2.

```powershell
python tests/marker/check_bte401_marker.py --mrna tests/marker/fixtures/NM_024334.gb --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb
```

```powershell
python tests/marker/check_bte401_marker.py --fetch
```

The harness is stdlib-only so it runs in CI before any dependency is installed.
`--fetch` is the only path that touches the network; it sends no personal
identifier.

## Overlap-based assembly

`engines/assembly/overlap_primer_design.py` designs primers whose tails carry
vector homology rather than a restriction site, so the PCR product itself joins
to the vector. Only the plasmid is cut. Supports Gibson, In-Fusion, LIC and
USER geometries, and validates each against rules that are computable from
sequence — arm Tm and GC, junction reading frame, hairpin proxy, synthesis
length, and the chew-back base constraint for LIC.

```powershell
python engines/assembly/overlap_primer_design.py --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb --mrna tests/marker/fixtures/NM_024334.gb --insertion-point 5130 --resume-at 6673 --homology 20 --engines gibson,lic
```

Requires Biopython. See AUDIT.md §3.6 for why this route avoids gap G-07: only
the plasmid is cut, and a site in a plasmid is never near a fragment end. G-07
remains **open for the restriction-cloning pipeline in `ccd/`**, which is why
the leader-base length is still an unvalidated user input there.

## Layout

```
ccd/
  inputs.py                       interactive request, saved as request.json
  retrieve.py                     NCBI fetch, caching and provenance
  enzymes.py                      hard filters and the weighted scoring model
  primers.py                      anchored candidate design, primer3 metrics
  assemble.py                     amplicon digest, ligation, construct checks
  figures.py                      the six figures
  style.py                        the shared design system
  report.py                       DOCX layout
  package.py                      CSV/JSON/FASTA writers, manifest, zip
  pipeline.py                     the orchestrator
run_designer.py                   entry point
engines/assembly/
  overlap_primer_design.py        Gibson / In-Fusion / LIC / USER primer design
tests/marker/
  check_bte401_marker.py          marker harness
  fixtures/NM_024334.gb           TMEM43 mRNA, MANE Select
  fixtures/OL989372_pET28a_derivative.gb   pET-28a-backbone surrogate vector
AUDIT.md                          plan audit and gap register
```
