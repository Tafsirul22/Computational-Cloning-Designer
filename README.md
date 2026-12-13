# Computational Cloning Designer

A local-first tool that takes a target gene and a plasmid sequence and produces a
traceable, sequence-level cloning design: CDS retrieval and QC, restriction and
primer analysis, in-silico assembly, verification predictions and a report with
full provenance.

It is a **design and documentation system**. It performs no laboratory work, and
every output separates computed results, proposed laboratory steps and
experimentally verified results.

## Status

Specification and marker harness. See [AUDIT.md](AUDIT.md) for the audit of the
development plan and the gap register that drives the build order.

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

Requires Biopython. See AUDIT.md §3.6 for why this strategy retires gap G-07.

## Layout

```
engines/assembly/
  overlap_primer_design.py        Gibson / In-Fusion / LIC / USER primer design
tests/marker/
  check_bte401_marker.py          marker harness
  fixtures/NM_024334.gb           TMEM43 mRNA, MANE Select
  fixtures/OL989372_pET28a_derivative.gb   pET-28a-backbone surrogate vector
AUDIT.md                          plan audit and gap register
```
