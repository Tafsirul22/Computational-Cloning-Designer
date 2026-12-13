# Test report

```
162 passed in 1.68s
```

Run with `python -m pytest tests -q`. `pytest.ini` promotes `UserWarning` and
`DeprecationWarning` to errors, so the run is clean, not merely green.

| Suite | Tests | Result |
|---|---|---|
| `tests/unit/test_primitives.py` | 36 | pass |
| `tests/integration/test_gene_cases.py` | 60 | pass |
| `tests/integration/test_overlap_design.py` | 43 | pass |
| `tests/negative/test_negative.py` | 23 | pass |

## Fixtures

Seven real records, committed so the default run needs no network. `--fetch` is
the only networked path.

| Accession | Record | Length | Role |
|---|---|---|---|
| `NM_024334.3` | TMEM43, MANE Select | 3230 bp | the marker insert |
| `NM_002046.7` | GAPDH | 1285 bp | **has an internal XbaI site at 745** — rejection control |
| `NM_000546.6` | TP53 | 2512 bp | second insert, 1182 bp CDS |
| `NM_000207.3` | INS (insulin) | 465 bp | short insert, 333 bp CDS |
| `NM_021064.5` | H2AC11 (histone H2A type 1) | 493 bp | **393 bp CDS** — the G-09 identity test |
| `OL989372.1` | pET-28a-ZaTdT12 | 6835 bp, circular | surrogate vector |
| `L09137.2` | pUC19 | 2686 bp, circular | no CDS features — BLOCK-path control |

## What the suite actually establishes

**Primitives.** Reverse complement is an involution and agrees with Biopython;
the codon table is complete at 64; translation agrees with Biopython and
discards trailing partial codons; `find_all` catches overlapping matches, which
a naive `str.find` loop misses.

**Parser parity.** The stdlib GenBank reader exists so CI can run before
Biopython installs — it is only justified if it agrees with Biopython, so that
is asserted on all seven records, sequence and length. Includes a regression
test for the wrapped-`/translation` bug that reported a 400 aa protein as 44 aa.

**CDS integrity on five genes.** For each: annotated coordinates, recomputed
length, `end - start + 1` consistency, codon-multiple length, start/stop codons,
translation byte-identical to the record's own `/translation`, and no internal
stops. The stdlib harness is asserted to reach the same numbers as Biopython on
every gene.

**Coordinate conventions** (G-06). `143..1345` must yield 1203 bp, not 1202. A
dedicated test pins Biopython's `search()` convention — it returns the position
*after* the cut, not the site start — across three different cut geometries
(XhoI +1, XbaI +1, NdeI +2). This caught a genuine off-by-one in the suite
itself during the first run.

**Circular topology** (G-05). An origin-spanning XbaI site is invisible to
`linear=True` and found by `linear=False`; linear and circular agree when no
site spans the origin.

**The audit's findings, as assertions.** G-01 (XbaI cut precedes the
Shine–Dalgarno motif by under 40 bp), G-02, G-03, G-04 (NcoI cuts TMEM43 at
516), the His-tag/thrombin frame, the C-terminal `LEHHHHHH*`, the Addgene
Open Enzyme screen (11 enzymes, clean/cut each asserted), both Type IIS options
cutting the insert, and the SacII offset disagreement with the reference repo.

**G-09 gains real evidence.** `NM_021064.5` H2AC11 has a **393 bp CDS = 131
codons = 130 aa + stop**, matching the reported 5070–5462 interval exactly.
That makes a core H2A type 1 variant a credible identity for the removed
fragment. The test says plainly that length agreement is evidence, not proof,
and that alignment is still required.

**Negative tests N001–N013.** Each asserts a *refusal*. N003 is the important
one: a missing vector yields `BLOCK` on all six vector-side checks, never
`FAIL`, and no construct length is invented. N002 is driven with real GAPDH
rather than a synthetic sequence. The suite also asserts the marker is a **dual
fixture** — the reference design must reach ≥18 PASS *and* ≥3 FAIL/FLAG, so a
build in which it passes cleanly fails the suite.

**Overlap designer on four inserts.** TMEM43, TP53, INS and H2AC11 into the same
pET-28a junction: no failures, tails carry vector homology and provably no
enzyme site, upstream junction in frame, and the C-terminal tag in frame once
the stop is removed — with the converse asserted too (retaining the stop
truncates before the tag, G-02 generalised). The TMEM43 fusion protein is
checked residue-wise: `MGSSHHHHHHSSGLVPRGSH` … `MAANYSSTST` … `LEHHHHHH`, in
that order. Construct length is computed, not asserted: 6835 − 1542 + 1200 =
6493 bp.

## Two things the run changed

1. **An off-by-one in a test, not the code.** `test_c_terminal_his_tag_follows_xhoi`
   assumed `search()` returned the site start. It returns the position after the
   cut. Fixed, and pinned by a new test so the convention can't drift — this is
   exactly the G-06 class of bug.
2. **A real spec refinement.** The arm-Tm window (48–72 °C) was being applied to
   all four engines, which flagged USER's 9 nt overhangs twice. Gibson and
   In-Fusion join by *annealing* their arms, so arm Tm is a genuine constraint;
   LIC and USER overhangs are generated enzymatically and are short by design.
   The check is now engine-aware and reports Tm as `INFO` for those two. USER
   went from 18 PASS / 2 FLAG to 18 PASS / 0 FLAG.

## Engine status at default arm lengths

| Engine | Arm | Result | Reading |
|---|---|---|---|
| Gibson | 25 nt | 13 PASS, 1 FLAG | GC-rich pET-28a leader; clean at 18–20 nt |
| In-Fusion | 15 nt | 14 PASS | viable |
| LIC | 14 nt | 12 PASS, **2 FAIL** | **correct rejection** — dGTP chew-back needs a G-free tail; needs a purpose-built LIC vector |
| USER | 9 nt | 18 PASS | viable |

The LIC failure is the suite's most useful single result: the engine refuses a
design that would not work at the bench, for a reason computed from sequence.

## Known limits

- The vector is a **surrogate**. Architecture-level conclusions transfer to any
  pET-28a; the absolute coordinates 5130 / 6673 do not.
- The hairpin check is a longest-self-complement proxy, not primer3
  thermodynamics. G-12 remains open.
- `--homology` on the CLI overrides every engine in the run, so mixing engines
  with one override can produce spurious verdicts. Use defaults, or one engine
  at a time.
- No vector-side test covers an insert whose chosen site is absent from a real
  pET-28a MCS, because the surrogate's MCS is occupied by its own insert.

---

# Update — designer package (v0.2.0)

`python -m pytest tests -q` → **197 passed**, no warnings, with
`-W error::UserWarning` clean on every end-to-end run.

The 35 new tests in `tests/integration/test_pipeline.py` cover the scoring
model, assembly arithmetic, primer design, the interactive prompt and the full
run. The marker case is asserted as a dual fixture at pipeline level: a run in
which `XbaI + XhoI` is accepted, or in which its construct checks pass, fails
the suite.

## What the run established, and what it changed

The engine, given only the sequences and the hard filters, selected
**NdeI + XhoI** and rejected the assignment's pair for removing the ribosome
binding site. That is AUDIT.md §2 G-01 reproduced by code rather than by
reading a map.

Five defects were found by running the thing and looking at every figure, not
by the tests:

| # | Defect | Why it mattered | Fix |
|---|---|---|---|
| 1 | The construct was spliced at the cut positions, so neither recognition site was regenerated | Every downstream digest prediction was wrong — the diagnostic gel would have shown one band where it should show two | `assemble.prepare_insert_fragment` builds the tailed amplicon and digests it, which is what actually happens at the bench |
| 2 | Frame was checked on the ligated fragment's raw length | The fragment deliberately starts mid-codon inside the regenerated site, so the check reported a correct design as broken | Frame is read from the vector's start codon through to the first stop, and the insert's own protein must appear verbatim in it |
| 3 | Both orderings of every pair were reported as accepted | `XhoI + NdeI` scores identically to `NdeI + XhoI` but would ligate the insert backwards | A pair is rejected when its upstream enzyme sits downstream in the vector |
| 4 | With no insertion window, any two unique backbone sites qualified | The engine proposed `HpaI + MluI`, which excises a region near the origin | The expression cassette is inferred from promoter/RBS and terminator and applied as a hard filter |
| 5 | A 200-site enzyme wrote every position into one label | `bbox_inches="tight"` expanded the saved PNG to 231 inches wide | Site lists and enzyme lists are truncated and wrapped; two tests assert figure dimensions stay sane |

Three further corrections came from viewing the figures: the cassette figure
translated arbitrary slices rather than the construct frame (it printed
plausible-looking peptides that were not the ones the construct makes), the
Sanger figure drew the reverse read pointing the wrong way, and the primer map
drew five identical rows because all candidates are anchored at the same
termini — it is now a base-resolution view of each terminus.

> **Note (round 5):** `ccd/verify.py`, `simulated_gel()`, `sanger_coverage()`, `verification_strategy.csv`, and `colony_pcr_predictions.csv` were later removed by owner decision so the tool models only the design and makes no predictions of experimental outcomes (see `RESULTS.md`).

The title block was also moved from figure-fraction to inch-based offsets, so
the subtitle no longer rides into the title's descenders on short figures.

## Still open

- **G-07** (cleavage efficiency near a fragment end) is unresolved. No
  machine-readable source was obtained — NEB returns HTTP 403 to automated
  clients, and the second attempt was declined by the permission classifier.
  The leader-base length remains a user input, documented as not validated,
  and the report says so under Limitations.
- Primer specificity is not checked against a genome or transcriptome.
- Double-digest buffer compatibility and star activity are not modelled.
