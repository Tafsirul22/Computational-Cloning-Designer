# Changelog

## [0.2.8] - 2026-12-26

A bug report from the desktop app: pointing it at a CFTR FASTA downloaded
from NCBI stopped the run with

    NM_000492.4 has no annotated CDS; supply --cds start..end

The diagnosis was right and the response was wrong twice over. It quoted a
command-line flag inside a GUI dialog, where the field is called "CDS span".
And it asked the user for coordinates they would have to look up on NCBI --
for a record whose accession was sitting in the FASTA header the whole time.

### Fixed
- **Annotation recovery (`ccd/retrieve.annotate_if_bare`)**: a FASTA carries
  the sequence and nothing else -- no CDS, no exons, no features at all. When
  a record arrives bare and its id is an NCBI accession, the annotated
  GenBank record is fetched and used instead. The reported CFTR FASTA now
  runs end to end and produces the same 9,687 bp construct as the annotated
  path.
  The fetched annotation is accepted **only** if its sequence is identical to
  the one in hand. Two versions of an accession can differ by an indel, which
  would shift every downstream coordinate and truncate the protein with
  nothing looking wrong. A mismatch is refused and explained.
  A failed fetch is a note, never an exception: offline, the run still
  reaches a message the user can act on.
- **The error message**, when recovery is impossible, now names the desktop
  field *and* the command-line flag, says what a FASTA lacks and where to get
  it, reports what recovery was attempted, and computes the longest open
  reading frame so the span can be pasted straight in. It says plainly that
  the longest frame is usually the coding sequence and occasionally is not --
  the tool suggests here, it does not decide.

### Verified
- `340 passed, 2 skipped` in `pytest`. Both skips are live NCBI queries,
  gated behind `CCD_LIVE_NCBI=1` and run separately: a failing suite should
  always mean failing code, never a failing connection.
- The reported failure reproduced, fixed, and pinned by twelve new tests in
  `tests/integration/test_bare_fasta_cds.py`, including the guard that
  refuses annotation from a non-identical sequence.

## [0.2.7] - 2026-12-26

A design that cannot be built is not a design. Earlier versions gave up when no
pair of enzymes fit, which on real genes happens often enough to matter. This
release makes the pipeline escalate instead of stopping, and takes a gene
symbol rather than an accession.

### Added
- **Escalation ladder (`ccd/pipeline.py`)**: five rungs, each tried only when
  the one before it fails, and each recorded in the report so the reader knows
  which was used. 1-2 conventional restriction cloning; 3 Type IIS primer
  tails; 4 domestication; 5 a vector proposed from parts.
- **Type IIS tails (`ccd/goldengate.py`)**: the enzyme cuts outside its own
  recognition sequence, so the overhang is whatever the primer specifies and
  the site leaves with the stuffer. The vector is still opened with ordinary
  enzymes and the two molecules are digested separately, so the Type IIS
  enzyme never meets the vector and its sites there do not matter.
  Spacer width is read off each enzyme (`fst5 - len(site)`): BsaI needs 1 base,
  BfuAI 4, BtgZI 10. Assuming one, as a first draft did, misplaces the cut.
- **Domestication (`ccd/domesticate.py`, rung 4)**: removes an internal site by
  synonymous substitution via DNA Chisel, then verifies independently that the
  protein, the length and the stop codon are unchanged and the site is gone.
  `resolve_constraints()` without `optimize()`, so the edit stays minimal.
  Reports whether the change is reachable from a primer (<=45 nt from an end)
  or requires synthesis -- a real cost, so it is stated rather than implied.
- **De novo vector proposal (`ccd/denovo.py`, rung 5)**: composes origin,
  marker, promoter, operator, RBS, polylinker and terminator, checks the
  Shine-Dalgarno spacing, and prefers enzymes that can actually be bought. The
  proposal is then judged by the same filters as any catalogue vector, and
  labelled "vector proposed, not obtained" -- it does not exist until somebody
  synthesises it.
- **Gene symbol input (`ccd/retrieve.py`)**: a gene and an organism are enough.
  Curated RefSeq is queried first rather than filtered afterwards, because
  NR4A1's one curated record fell outside the result window and a predicted
  `XM_` transcript came back instead. Deliberately mRNA, not genomic DNA:
  *E. coli* cannot splice out introns. Prokaryotic genes, annotated on the
  genome, get an actionable error rather than a 4.6 Mb chromosome.
- **Agent prompt (`ccd/agent_prompt.py`)**: every run writes
  `report/agent_prompt.txt`, repeated as section 9 of the .docx -- the record,
  route, enzymes, primer sequences in full, and the files produced. It names
  the checks that failed on purpose: an agent told a design is validated will
  write that it is.
- **Methylation (`ccd/methylation.py`)**: Dam and Dcm blocking is judged per
  site in its own context, not per enzyme. `TCTAGA` is clean; `TCTAGATC` is
  Dam-blocked. Only the vector digest is affected, PCR product being
  unmethylated.
- **Diagnostic digest (`ccd/digest.py`)**: picks a digest that tells clone from
  parent, modelling what a gel really shows -- fragments under 100 bp lost in
  the dye front, bands within 10% co-migrating.
- **Vector catalogue (`ccd/catalogue.py`)**: indexes GenBank files and reports
  which enzymes open a vector without cutting anything it needs.

### Fixed
- Rung 4 sets the route to `type_iis_domesticated`, which an exact string
  comparison against `"type_iis"` did not match. The whole branch was skipped:
  no plan, no construct, and an empty check table that reads exactly like a
  clean pass.
- The start codon is not at the fragment's first base. The fragment carries
  part of each site -- `TCGAC` from SalI at one end, a single `G` from NheI at
  the other -- so both ends were off and a correct construct read as
  truncated.
- `_orf_start` took the first `AAGGAG` anywhere in the plasmid for the ribosome
  binding site. True of pET-28a by luck; on a proposed vector it matched inside
  the kanamycin marker and read the frame from within it.
- Enzyme selection named enzymes no supplier stocks, and reported rejection
  reasons that were merely alphabetically first rather than informative.
- The catalogue offered AsiSI, which cuts once inside KanR, as a usable
  cutter: unique is not the same as safe. Separating the two leaves 11 of 42,
  which is exactly pET-28a's real polylinker.

### Verified
- `329 passed` in `pytest`, plus one live NCBI query run separately.
- All five rungs demonstrated end to end; construct sizes verified against the
  earlier hand-checked runs (REN 6,465 bp, NR4A1 7,041 bp, CFTR 9,687 bp).
- 3,729 human CDSs from Ensembl: 99.5% resolved conventionally, 0.5% by Type
  IIS, none unresolved. Escalation tracks composition, not length -- every
  gene over 4 kb resolved conventionally while the escalations sat between
  495 and 1,662 bp.

### Known limits
- The catalogue holds one vector. The mechanism works; the content needs
  sourcing.
- Stress-tested against a single backbone.
- A proposed vector carries no affinity tag, so the two tag checks fail by
  design.

## [0.2.0] - 2026-12-18

### Added
- **PySide6 Desktop GUI (`ccd/gui/`)**: Soft Blue & Green themed workstation with 6 navigation tabs (`Project`, `Enzymes`, `Primers`, `Construct`, `Expression`, `Reports`), live plasmid/cassette previews, and 1-click BTE401 preset.
- **Multi-Format Vector & Sequence Support (`ccd/retrieve.py`)**: Added SnapGene (`.dna`), FASTA (`.fa`/`.fasta`/`.fna`), EMBL (`.embl`), `.xdna`, `.gck`, and NCBI accession support for vectors and inserts.
- **G-07 5' Flanking Leader Validation (`ccd/enzymes.py`)**: Curated vendor cleavage-near-end table (`CLEAVAGE_NEAR_END_NT`) with `"auto"` balanced leader selection and Dam/Dcm/homopolymer checks.
- **Overlap Assembly Pipeline Integration (`ccd/pipeline.py`, `ccd/assemble.py`)**: Unified `strategy="overlap"` (Gibson, In-Fusion, LIC, USER) into the main orchestrator, DOCX report, and ZIP package.
- **Host Expression Feasibility (`ccd/expression.py`)**: Added CAI, rare-codon fraction/clusters, GC/GC3, extreme GC windows, internal Shine-Dalgarno, and homopolymer analysis (`G-23`).
- **Installable & Standalone Distribution (`pyproject.toml`, `packaging/`)**: Added `ccd` / `ccd-cli` entry points, PyInstaller spec (`ccd.spec`), Inno Setup script (`ccd.iss`), and `build_distro.py` (with optional `--harden` via `bla-agents`).
- **Documentation**: Added [USER_MANUAL.md](USER_MANUAL.md) with screenshots of all 6 GUI pages, plus [CONTRIBUTING.md](CONTRIBUTING.md), [SECURITY.md](SECURITY.md), and [DISCLAIMER.md](DISCLAIMER.md).

### Verified
- `212 passed` in `pytest` (including GUI smoke tests and multi-format/G-07/overlap/expression tests).
- Standalone `CloningDesigner.exe --smoke-test` verified end-to-end in an isolated temp directory.
