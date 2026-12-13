# Pipeline audit — Computational Cloning Designer v1.0 plan

Audit of `Computational_Cloning_Designer_Complete_Development_Plan.docx` against
`BTE401_Assignment_03_Complete_Workflow_Guide.docx`, with the BTE401 reference
assignment (TMEM43 → pET-28a-H2A.1, XbaI/XhoI) used as the positive test marker.

Everything below that is marked **verified** was recomputed from live sequence
records, not taken from either document. Reproduce with:

```powershell
python tests/marker/check_bte401_marker.py --mrna tests/marker/fixtures/NM_024334.gb --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb
```

---

## 1. Marker result

`NM_024334.3` (MANE Select, fetched from NCBI) and a real pET-28a-backbone
plasmid record were run through the harness: **20 PASS, 1 FAIL, 2 FLAG**.

**What the assignment gets right (insert side — verified):**

| Claim | Recomputed |
|---|---|
| CDS at 143–1345 | exact match in NM_024334.3 |
| CDS length 1203 bp | 1203 bp |
| CCDS2618.1 | present as `/db_xref` on the CDS |
| Translation | 400 aa, byte-identical to the RefSeq protein, no internal stops |
| Forward primer `ATGGCCGCGAATTATTCCAG` | anneals at CDS position 1, 20 nt, GC 50.0% |
| Reverse primer `TCACTCCAACTTTTTGGCTGG` | reverse-complement is exactly CDS 1183–1203; correct orientation |
| XbaI/XhoI absent from the insert | 0 internal sites each |

So the insert-side design is clean. The marker is a good positive control: a
correct implementation must reproduce all of the above.

**What it gets wrong (vector side):** three findings, below as G-01 to G-03.
These are the important part of this audit, because the development plan's test
suite (§11.1, T001–T014) would pass the reference design despite them.

---

## 2. Tier A — findings that make the design biologically wrong

### G-01 — XbaI/XhoI cloning deletes the ribosome binding site. **Fatal. Verified.**

In the pET-28a backbone the order along the expression cassette is:

```
T7 promoter → lac operator → XbaI (TCTAGA) → RBS (AAGGAG) → ATG · His6 · thrombin → NdeI → [insert] → XhoI → His6 → stop
            ·················· 28 bp ··················
```

Measured on a real pET-28a-backbone record: the single XbaI site sits **28 bp
upstream of the Shine–Dalgarno motif** and 40 bp upstream of the start codon.
An XbaI + XhoI double digest therefore excises the RBS, the start codon, the
N-terminal His6 tag and the thrombin site along with the old insert. The TMEM43
amplicon supplies none of them, so the resulting plasmid has **no
translation-initiation signal at all** — it is transcribed and not translated.

The assignment notices the symptom ("removal of an RBS with the H2A.1 insert")
and treats it as acceptable. The workflow guide is right to call this out
(§8, "RBS and translation initiation"), but the development plan only asks the
software to "inspect" the RBS (§4.9, §10) — inspection is not a verdict.

**Fix — required behaviour:** the vector analyser must carry a set of
*protected features* (promoter, operator, RBS/translation-initiation region,
selectable marker, origin, tags in frame). Any proposed digest whose excised
fragment intersects a protected feature is a **hard failure** for an expression
design, not a warning. `N006`-style flagging is not enough: the construct must
not be presentable as validated.

**Fix — corrected design the engine should propose instead (verified against
the TMEM43 CDS and a pET-28a backbone):**

- Upstream enzyme **NdeI (CATATG)** — zero sites in the TMEM43 CDS, unique in
  the vector, and positioned *downstream* of the RBS and in frame with the
  N-terminal His6–thrombin leader (`M G S S H H H H H H S S G L V P R G S H M`,
  the final `ATG` being NdeI's own). RBS retained, tag retained, frame intact.
- Downstream enzyme **XhoI (CTCGAG)** — unchanged, zero internal sites.
- Reverse primer **drops the native stop codon**, so the insert reads in frame
  into the vector's `CTCGAG CACCACCACCACCACCAC TGA` → `…-L-E-His6-stop`.
  1200 bp from ATG is divisible by 3, so the C-terminal fusion is in frame.

Net result: N-terminally His6-tagged, thrombin-cleavable, C-terminally
His6-tagged TMEM43 with an intact RBS — versus the reference design's untagged,
untranslatable construct.

### G-02 — The reverse primer carries the stop codon, so no C-terminal tag is possible. **Verified.**

`TCACTCCAACTTTTTGGCTGG` begins `TCA`, the reverse complement of the native
`TGA`. Translation therefore terminates at the end of the insert. Combined with
G-01 (N-terminal tag excised), the reference construct encodes an **untagged**
protein — which contradicts using an affinity-tag expression vector at all, and
leaves no purification handle.

**Fix:** the primer module must classify every design as *stop-retained* or
*stop-removed* and cross-check it against the tag architecture found in the
vector. Stop-retained + "C-terminal tag intended" is a hard failure. The plan's
§4.8 keeps tails separate from annealing regions (good) but never reconciles
the stop-codon decision with the vector's tags.

### G-03 — The reported deletion interval cannot be the XbaI/XhoI fragment. **Verified.**

Reported: 5070–5462. Measured against a pET-28a-layout plasmid, the XbaI cut
lies **40 bp away** from 5070 — the gap is exactly the RBS + start codon +
tag-leader stretch from G-01. A fragment produced by a digest must begin at a
cut position, so 5070–5462 describes the *previous insert's own boundaries*,
not what this digest removes.

Separately, the interval is **393 bp = 131 codons = 130 aa + stop**, which is
exactly a core histone H2A type 1 coding sequence — so the interval is a
credible annotation of the old insert, just not of the proposed deletion.

**Fix:** never accept a reported interval. Derive the excised fragment from
computed cut positions, then *report* the discrepancy against the claimed
interval rather than silently using either. The plan says to treat 5070–5462 as
a hypothesis (§4.10) but does not say what to do when it fails — add: block the
assembly and surface both numbers.

---

## 3. Tier B — correctness gaps in the specification

| ID | Gap | Why it matters | Fix |
|---|---|---|---|
| **G-04** | Plan does not pre-reject the obvious alternative upstream enzyme. **NcoI has an internal site in the TMEM43 CDS at position 515 (verified)**, and `ApaI`(×2), `BamHI`, `HindIII`, `SalI`, `StuI` also cut internally. | A naive "fix the RBS problem" would reach for NcoI and silently linearise the insert. | Ship the internal-site screen as a *blocking* pre-filter before any ranking (plan §5.2 has it as a filter — make the marker test assert it). |
| **G-05** | No circular-topology handling. Plan never states that site search and fragment arithmetic must wrap the origin. | A site spanning position 1 is missed; every fragment size downstream is wrong. | **Solved by the library** — `XbaI.search(seq, linear=False)` finds an origin-spanning site that `linear=True` misses (verified: position 73 vs `[]`). Use it rather than hand-rolled concatenation; still refuse to compute fragments when topology is `unspecified`. |
| **G-06** | Coordinate convention undefined, and §2.1 mis-states it: it calls 143–1345 coordinates "in the gene sequence". **They are 1-based inclusive on the mRNA `NM_024334.3` (verified).** | Resolving them against the gene/genomic record returns the wrong sequence entirely. | Declare one convention (1-based inclusive) plus an explicit `reference_frame` field (`mRNA` / `genomic` / `plasmid`) on every coordinate in the schema. |
| **G-07** | Leader/flanking base counts are a placeholder ("not specified"). | XbaI and XhoI both cleave poorly near a fragment end; too short a tail means the digest quietly fails. | **Avoided by design — see §3.6.** The requirement only exists because a *short linear amplicon* is being cut near its terminus. Switch to overlap-based assembly, where only the plasmid is cut, and the dataset stops being needed. Still required if the design stays with restriction or Type IIS cloning: the Biopython/REBASE catalogue has 19 fields per enzyme and **none** carries flanking-base or cleavage-efficiency data (verified) — it is a bench measurement, not derivable from sequence — so curate a vendor table into `databases/restriction_database/cleavage_near_end.csv` with `source`, `retrieved_on`, `retrieved_by`. |
| **G-08** | Methylation treated as a static enzyme property (§4.6, §5.2). | Dam/Dcm blocking depends on the *engineered junction* — `TCTAGA` + the insert's first bases may create `GATC` — and on host genotype. DH5α is dam+/dcm+. | **Partly solved by the library:** `enzyme.is_methylable()` exists (`True` for XbaI, XhoI, NdeI — verified), but it is a coarse boolean with no sequence context. Keep it as the first filter, then evaluate `site + primer[:6]` for `GATC` / `CCWGG` and cross-reference a host-genotype table. (For TMEM43 both junctions are clean — verified.) |
| **G-09** | "H2A.1" identified by label only; no accession anywhere in the plan. | §10 correctly forbids trusting a feature label, but then supplies nothing to align against. | Resolve to a specific H2A type 1 accession; the 393 bp / 130 aa constraint narrows it to a core variant. Require alignment identity ≥ a stated threshold before the fragment may be called H2A.1. |
| **G-10** | The exact pET-28a-H2A.1 sequence is declared a *blocking* dependency (§2.3), which stalls the whole roadmap. | M4–M6 and the acceptance test (§14) all hang on a file that may never arrive. **There is also no clean pET-28a(+) backbone record in GenBank — searched; only derivatives such as `OL989372` (6835 bp) carry it.** | Three-way unblock: (a) accept a user GenBank; (b) build a *surrogate* fixture from a derivative's backbone + a referenced H2A CDS, stamped `SURROGATE` in every output; (c) otherwise run all insert-side checks and emit explicit `BLOCK` rows. The harness already does (c), so M1–M3 and most of M4 stop being blocked. |
| **G-11** | "Do not claim identical data to NEBcutter" (§10) with no mechanism. | Unenforceable intent. | Pin the Biopython version, write `enzyme_source_manifest.json` at import, and add a parity test that diffs the local catalogue against a dated NEBcutter spot-check for the enzymes actually used. |
| **G-12** | Primer3 parity unaddressed. Primer3Plus web defaults ≠ `primer3-py` defaults, and Tm depends on the formula: these two primers give ~52 °C under the GC rule (verified) and materially higher under nearest-neighbour. | The assignment's screenshot values will never reproduce, and the report will contradict its own figure. | Pin thermodynamic parameters, salt and oligo concentration in config; print them next to every Tm; add a tolerance-based regression test rather than an equality test. |
| **G-13** | No NCBI access etiquette in §7. | E-utilities requires `tool=`, asks for contact/API key, and rate-limits to 3 req/s (10 with a key). Unthrottled retrieval gets the IP blocked. | Add `tool`/`api_key` config, a token-bucket limiter, retry-with-backoff, and mandatory `accession.version` pinning. Never put a personal identifier in a URL by default. |
| **G-14** | T001–T003 hit the network (§11.1). | Flaky CI; a RefSeq revision silently breaks the build. | Default to recorded fixtures under `tests/marker/fixtures/`; make live retrieval an opt-in `--fetch` run, checked on a schedule, that diffs against the fixture and reports drift. |
| **G-15** | Only two result states exist (pass / warn-or-block, §10–§11). | §11.2 wants "do not claim final assembly was simulated" but gives no state to express it, so "missing vector" collapses into "fail". | Adopt a four-state model — `PASS` / `FAIL` / `BLOCK` (undecidable, input missing) / `FLAG` (reproduced but unsound). Implemented in the harness. |
| **G-16** | No category for "computationally correct, biologically unsound". | This is the single biggest hole: G-01 and G-02 pass every check in §11.1. Sites are unique, no internal cuts, primers anneal, junctions assemble, length computes — and the construct cannot express. | The `FLAG` state plus the protected-feature rule from G-01. Add marker assertions that the engine *rejects* XbaI/XhoI for this vector. |
| **G-17** | Checksums specified (§6.1) with no canonicalisation. | Case, line endings and U/T differences change the hash, so checksums won't reproduce across imports. | Normalise to uppercase DNA, strip whitespace, then hash; record the normalisation version alongside the digest. |
| **G-18** | IUPAC ambiguity codes unhandled in site search. | Enzymes with degenerate recognition sequences (`CACNNNGTG`, `CCWGG`) are silently skipped. | Expand IUPAC to a regex character class at catalogue-load time; add a unit test per degenerate enzyme. |

---

## 3.5 What `Bio.Restriction` actually supplies — verified against Biopython 1.86

The plan says only that Bio.Restriction "does not, by itself, implement the
complete cloning-selection logic" (§5.2). That is true but too vague to build
from. Measured, with a catalogue of **1088 enzymes** and 19 fields each:

**Available — use the library, do not reimplement:**

| Need | API | Example (verified) |
|---|---|---|
| Exact cut geometry | `elucidate()` | XbaI `T^CTAG_A`, XhoI `C^TCGA_G`, NdeI `CA^TA_TG` |
| Overhang sequence and polarity | `ovhg`, `ovhgseq`, `is_5overhang()`, `is_blunt()` | XbaI `CTAG`, XhoI `TCGA`, both 5′ |
| **Sticky-end compatibility** | **`a % b`** | `XbaI % XhoI` → `False`; `XhoI % SalI` → `True` |
| Circular site search | `search(seq, linear=False)` | see G-05 |
| Methylation sensitivity | `is_methylable()` | coarse boolean, see G-08 |
| Reaction temperatures | `opt_temp`, `inact_temp` | XbaI 37 °C / 65 °C |
| Supplier availability | `suppl`, `supplier_list()` | XbaI from 12 suppliers |
| Isoschizomer relationships | `isoschizomers()`, `equischizomers()`, `neoschizomers()` | — |
| Stable identifier | `uri` | `identifiers.org/rebase:2126` |

This replaces most of what the plan assigns to "supplier documentation" (§4.6)
and gives the REME's *directional assembly* hard filter a real primitive:
`XbaI % XhoI == False` proves the two ends cannot religate, which is exactly
what makes the cloning directional.

**Two cautions found while testing:**

1. `compatible_end()` called with no argument is **noisy** — it returns the same
   leading set (`FspEI`, `LpnPI`, `MspJI`, `SgeI`, …) for both XbaI and XhoI,
   because those are variable-overhang Type IIG enzymes that match almost
   anything. Rank with the `%` operator on specific pairs instead.
2. A **compatible-end trap** the plan never mentions: `XhoI % SalI` and
   `XhoI % AvaI` are both `True` — they all leave `TCGA`. Any design that puts
   a compatible-end enzyme on both flanks loses directionality and permits
   self-religation. Add this as a hard filter: *the two chosen enzymes must have
   incompatible ends.*

**Not available — still needs an external, provenance-tracked dataset:**

| Need | Finding |
|---|---|
| Flanking bases for cleavage near a fragment end | No such field exists (G-07) |
| Double-digest buffer compatibility | `buffers(supplier)` returns `None` for `'N'`, `'B'`, `'R'` — the field is a stub |
| Star activity, methylation *context* | Not modelled |

So the plan's §5.2 conclusion is correct, but the missing piece is narrower than
stated: **buffer compatibility and cleavage-near-end efficiency only.**
Everything else about ends and geometry is already in the library.

---

## 3.6 Strategy change: build the sticky ends into the PCR product

Put *vector homology* in the primer tail instead of a restriction site, and the
amplicon carries the joining information itself. The amplicon is then never
digested — **only the plasmid is cut, and a site in a plasmid is nowhere near a
fragment end**, so the cleavage-near-end requirement (G-07) does not arise at
all. The blocked NEB dataset stops being on the critical path.

It also removes the constraint that caused G-01 and G-02: the junction no
longer has to land wherever a restriction site happens to sit, so the insert can
be placed exactly at the start codon with the RBS and both tags intact.

Implemented in [`engines/assembly/overlap_primer_design.py`](engines/assembly/overlap_primer_design.py).

### Design produced for the marker case (verified)

Junction placed after vector base 5130 (`…GGCAGCCAT`), resuming at 6673
(`CTCGAG…`), native stop removed:

```
forward 5'-tggtgccgcgcggcagccat ATGGCCGCGAATTATTCCAG-3'   (40 nt)
reverse 5'-tggtggtggtggtgctcgag CTCCAACTTTTTGGCTGGCA-3'   (40 nt)
            └ vector homology ┘ └── gene-specific ───┘
```

Checks: **14 PASS, 0 FLAG, 0 FAIL.** The reconstituted protein reads
`…L V P R G S H · M A A N Y S S T S T…` at the N-terminus and
`…K L E · L E H H H H H H ·stop` at the C-terminus — RBS retained, N-terminal
His6 + thrombin retained, C-terminal His6 now fused, 1200 bp divisible by 3.
Both failures of the reference design are resolved, with no enzyme site in
either primer.

### Why this is the stronger fix

The constraints this strategy introduces are **computable from sequence**,
unlike cleavage efficiency. The engine can verify them offline:

| Engine | Homology | Rule the engine must enforce |
|---|---|---|
| Gibson / NEBuilder | 20–40 bp | arm Tm and GC in range; arm unique in the construct; no hairpin across the junction |
| In-Fusion | 15 bp | as above, shorter arm |
| LIC (T4 pol + single dNTP) | 12–15 nt | **tail must be free of the chew-back base** for the full overhang length |
| USER | 8–10 nt | one dU in the tail; overhang non-palindromic; needs a U-tolerant polymerase (PfuX7), not Taq or standard Phusion |

Two results worth keeping as regression assertions:

1. **Gibson passes at a 20 nt arm and flags at 22–25 nt** — the pET-28a leader
   `GGCCTGGTGCCGCGCGGCAGCCAT` is 75–80% GC, so a longer arm runs the arm Tm to
   76.9 °C. Arm length must be tuned per junction, not fixed by the method.
2. **LIC correctly FAILS on this vector** — the dGTP chew-back constraint allows
   only 1 nt before the first G upstream and 3 nt downstream, against the 13 nt
   needed. This is the right answer: LIC needs a purpose-built LIC-compatible
   vector with an engineered G-free stretch, and the engine should say so rather
   than emit primers that will not work.

### Scope caution

BTE401 itself requires restriction digestion and ligation, so the **assignment
report must still present the XbaI/XhoI-class design** — overlap cloning is a
software capability, not a substitute for what is being marked. Keep the
restriction engine as the marker path (and keep its FAIL/FLAG verdicts), and add
overlap assembly as a second engine behind the same validation interface. This
pulls Gibson and LIC forward out of §1.3 "future expansion", where the plan had
deferred them.

---

## 3.7 Two further sources, assessed

### Addgene FreeGenes Open Enzyme Collection

<https://www.addgene.org/depositor-collections/open-enzyme/> — 12 restriction
endonucleases: EcoRI, Eco31I, NotI, HindIII, PstI, SfiI, DpnI, SapI, EcoRV,
XbaI, NcoI (+ one ambiguous "Bst HF" entry, absent from the REBASE catalogue and
probably a misfiled polymerase).

**What it is, precisely:** plasmids *encoding* enzyme genes, not purified enzyme.
The page states the parts "are not functional by themselves" and must be cloned
into an expression vector and expressed in *E. coli*; the selection marker on
every plasmid is ampicillin. So this is a **procurement route, not a reagent
catalogue** — adopting it means expressing and purifying the enzyme first.

**What it fills:** the `enzyme_suppliers` table (§6.2) gains an open/low-cost
tier — `source='Addgene Open Enzyme'`, `catalogue_reference=<Addgene ID>`,
`format='plasmid; requires expression'`. That supports a hard filter the plan
does not have and which matters in practice: **can the user actually obtain this
enzyme?** It does **not** supply cleavage-near-end data or double-digest buffer
compatibility, so G-07 is unaffected.

**Findings for the marker case (verified against the TMEM43 CDS):**

| Finding | Detail |
|---|---|
| XbaI is sourceable | Addgene 165567 |
| **XhoI is not in the collection** | the assignment's pair cannot be fully sourced this way |
| NcoI is sourceable but unusable | cuts the insert at 516 |
| Clean in the insert | EcoRI, EcoRV, NotI, PstI, SfiI, XbaI |
| Cut the insert → rejected | HindIII (296), NcoI (516), DpnI (309, 986), Eco31I (86, 1017), SapI (1112) |
| **Golden Gate is closed off for this insert** | both Type IIS options cut it — Eco31I twice, SapI once |

A bonus worth noting given §3.6: the collection also carries **T5 exonuclease
(165559)**, **Taq DNA ligase (165535)** and thermostable polymerases — the full
Gibson enzyme set — plus **UDG (165531)** for USER cloning. The overlap strategy
is itself sourceable from here. It also ships matched methyltransferases
(M.XbaI, M.EcoRI, M.NotI, M.PstI, M.SapI, M.EcoRV, M.NcoI), which is useful
material for the methylation modelling in G-08.

Vector-side site availability must be re-checked against the real plasmid: the
surrogate's MCS is occupied by its own insert, so its zero counts for EcoRI,
NotI, HindIII and SalI are an artefact, not a property of pET-28a.

### `harshitmishra0310/restriction_site`

<https://github.com/harshitmishra0310/restriction_site> — MIT, no dependencies,
30 enzymes, one script. A clear teaching tool, and its README is honest about its
own limits. **As a component it is a strict subset of `Bio.Restriction`, so there
is nothing to adopt** — but it was worth reading, because cross-checking it
produced one real result:

- **`SacII` has the wrong cut offset.** The script stores `("CCGCGG", 2)`,
  placing the cut at `CC^GCGG`. REBASE gives `CC_GC^GG` — offset 4, a 2-nt 3′
  overhang. The other 29 entries match REBASE exactly (29/30 verified). Worth
  reporting upstream; the repo's README explicitly asks for exactly this kind of
  reference validation.

The structural reason it cannot be a dependency is that it stores **one integer
per enzyme**, which models only the top-strand cut. That cannot express the
bottom-strand cut, so it cannot express an overhang — and the overhang *is* the
sticky end:

```
EcoRI   G^AATT_C   ovhg -4  'AATT'  5' overhang
PstI    C_TGCA^G   ovhg +4  'TGCA'  3' overhang
HaeIII  GG^_CC     ovhg  0  ''      blunt
```

All three collapse to a single number in that model, so compatibility, 
directionality and blunt-vs-sticky are all unrepresentable. It also has no
circular-topology support (G-05), no IUPAC handling (G-18) — note `SfiI`
(`GGCCNNNNNGGCC`) could not be screened without it — and no provenance.

**Verdict:** keep `Bio.Restriction` as the engine. The useful output of this
comparison is the SacII bug report and a confirmation that the 30-enzyme
offsets are otherwise sound.

---

## 4. Tier C — engineering and project shape

- **G-19 — build order.** §12 reaches a PySide6 UI and PyInstaller packaging at
  M6, with no runnable entry point before then. Invert it: ship a
  `ccd` CLI (Typer/argparse) over a pure library from M1, so every milestone is
  demonstrable and testable. The UI becomes a thin shell over a proven core.
  This also matters for the GitHub goal — a reviewer can run a CLI in ten
  seconds; nobody installs a desktop build to evaluate a repo.
- **G-20 — duplicated reporting stack.** python-docx *and* ReportLab (§8,
  Appendix B) means writing every report twice and drifting. Pick one path:
  build the DOCX, convert to PDF.
- **G-21 — nothing about repository hygiene.** For the portfolio goal, add:
  pinned `requirements.txt` + lockfile, GitHub Actions running the marker
  harness on push, a licence, and a one-command example that produces the
  BTE401 report from the committed fixtures. The marker run is the repo's best
  artefact — it is a reproducible scientific regression test, which is rare in
  student projects.
- **G-22 — §5.3 scaffold is misleading.** `Analysis(CommOnly, …).without_site()`
  only screens the insert; `CommOnly` is supplier-dependent and unpinned. Keep
  it, but label it as insert-side pre-filtering only.
- **G-23 — missing module: expression feasibility.** Not in the plan at all. For
  a *prokaryotic expression* design the report should assess rare-codon content
  for *E. coli*, and flag that **TMEM43 is a multi-pass membrane protein**,
  which makes soluble expression in *E. coli* unlikely regardless of a perfect
  construct. This is the kind of caveat that separates a design tool from a
  sequence manipulator, and it is cheap to add.

---

## 5. Recommended change to the roadmap

1. Keep M1 (sequence core) as planned; it already passes.
2. Move the **protected-feature / translation-initiation rule (G-01)** and the
   **four-state result model (G-15/G-16)** forward into M1–M2. They are the
   reason the tool is worth building; everything else is plumbing.
3. Replace "obtain the exact vector" as a blocker with the three-way unblock in
   G-10, so M3–M4 can proceed now.
4. Add to §11.1 three negative assertions drawn from this audit:
   - `N011` — upstream enzyme excises the RBS → reject the design.
   - `N012` — stop-retained primer + intended C-terminal tag → reject.
   - `N013` — reported deletion interval not coincident with a computed cut →
     block assembly and report both values.
5. Keep the BTE401 marker as a *dual* fixture: it must PASS the insert-side
   checks and FAIL/FLAG the vector-side ones. A build where the reference
   design passes cleanly is a regression.

---

## 6. Provenance

| Item | Source | Retrieved |
|---|---|---|
| `NM_024334.3` (TMEM43 mRNA, MANE Select) | NCBI Nucleotide via E-utilities | 2026-12-13 |
| pET-28a-backbone plasmid `OL989372.1`, 6835 bp, circular | NCBI Nucleotide via E-utilities | 2026-12-13 |
| Enzyme catalogue (1088 enzymes, REBASE-derived) | `Bio.Restriction`, Biopython 1.86 | 2026-12-13 |
| Open Enzyme restriction endonuclease list | addgene.org/depositor-collections/open-enzyme/ | 2026-12-13 |
| 30-enzyme offset table (cross-check only) | github.com/harshitmishra0310/restriction_site, MIT | 2026-12-13 |
| NEB cleavage-near-end table | **not retrieved** — neb.com returns HTTP 403 to automated clients | — |
| REBASE / vendor equivalents of that table | **not retrieved** — fetch blocked in this session, pending approval | — |
| Assignment values | `BTE401_Assignment_03_Complete_Workflow_Guide.docx`, `Computational_Cloning_Designer_Complete_Development_Plan.docx` | supplied |

`OL989372.1` is a *surrogate*: it carries the pET-28a expression cassette but is
not the assignment's pET-28a-H2A.1 plasmid. Conclusions G-01 and G-03 rest on
the XbaI → RBS → start-codon spacing, which is a fixed property of the pET-28a
backbone, so they transfer; the absolute coordinates do not. Re-run the harness
against the real plasmid before quoting any position in a report.

---

## 7. Implementation record (v0.2.0)

The gaps below are now closed in code rather than only described. Each row
names the module that enforces it and the test that would catch a regression.

| Gap | Status | Enforced by | Regression test |
|---|---|---|---|
| G-01 digest removes the RBS | **closed** | `enzymes.evaluate_pair` hard filter H5, with the RBS located from sequence when unannotated (`pipeline._protected`) | `test_xbai_xhoi_rejected_for_removing_the_rbs`, `test_marker_preset_is_still_a_dual_fixture` |
| G-02 retained native stop blocks the C-terminal tag | **closed** | `keep_native_stop` drives the insert, and the C-tag check reads the construct ORF | `test_construct_reconstitutes_the_tagged_reading_frame` |
| G-03 reported deletion interval | documented | — | — |
| frame across both junctions | **closed** | `assemble.validate` with `orf_start` and `insert_peptide` | `test_construct_reconstitutes_the_tagged_reading_frame` |
| directional cloning | **closed** | compatibility check plus the vector-order filter | `test_inverted_pair_ordering_is_rejected` |
| insert must land in the transcription unit | **closed** | `pipeline._cassette_window` as a hard filter | `test_window_excludes_backbone_sites` |
| recognition sites regenerated on ligation | **closed** | `assemble.prepare_insert_fragment` | `test_tailed_fragment_regenerates_both_sites`, `test_junctions_restore_the_recognition_sequences` |
| G-07 cleavage near a fragment end | **open** | — | — |

### Scoring model

```
score = Σ wᵢ · sᵢ   over  vector_context 20, directionality 20,
                          frame_and_tags 20, overhang 15,
                          availability 15, insert_margin 10
```

Each `sᵢ ∈ [0, 1]`; weights sum to 100 and that is asserted by
`test_weights_sum_to_one_hundred`. The score ranks only pairs that have already
passed every hard filter — a rejected pair is reported with its score and its
reason so the reader can see why it was excluded, and `enzymes.formula_text()`
prints the model into the report.

### Isoschizomer collapsing

`enzymes._collapse_isoschizomers` keeps one representative per cut signature
(`elucidate()`), preferring an Addgene Open Enzyme, then the most widely
supplied. Without it the ranking is padded with rows that differ only in
supplier name. An explicit shortlist is never collapsed.

### What the engine produced on the marker case

Given `NM_024334.3` and the pET-28a derivative, with no enzyme specified, it
selected **NdeI + XhoI**, excised 1,545 bp, placed a 1,202 bp fragment and
produced a 6,493 bp construct whose reading frame is

```
MGSSHHHHHHSSGLVPRGSH · TMEM43 (400 aa) · LEHHHHHH *        428 aa
```

This is the corrective design recommended in §2, reached from sequence by the
filters alone.
