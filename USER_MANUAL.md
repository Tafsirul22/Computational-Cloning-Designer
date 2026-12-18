# Computational Cloning Designer — User Manual

**Version:** `0.2.0`  
**Scope:** Computational Cloning & Construct Design (Restriction Cloning + Overlap Assembly)

---

## Table of Contents

1. [Installation](#1-installation)
2. [Quick Start (1-Click Example)](#2-quick-start-1-click-example)
3. [Interface Walkthrough (All 6 Pages)](#3-interface-walkthrough-all-6-pages)
   - [3.1 Project & Overview](#31-project--overview)
   - [3.2 Enzymes](#32-enzymes)
   - [3.3 Primers](#33-primers)
   - [3.4 Construct](#34-construct)
   - [3.5 Expression](#35-expression)
   - [3.6 Reports](#36-reports)
4. [Supported Input Formats](#4-supported-input-formats)
5. [Cloning Strategies & Rules](#5-cloning-strategies--rules)
6. [Output Package Structure](#6-output-package-structure)
7. [Command-Line Interface (CLI)](#7-command-line-interface-cli)
8. [Scientific Caveats](#8-scientific-caveats)

---

## 1. Installation

### Option A: Standalone Windows App (No Python Required)
1. Download `CloningDesigner-v0.2.0-win64.zip` from the GitHub Releases page (or build locally with `python packaging/build_distro.py`).
2. Verify the SHA-256 checksum against `SHA256SUMS.txt`.
3. Extract the archive and double-click **`CloningDesigner.exe`**.
   - Outputs are saved to `Documents\CloningDesigner_Output\` by default so it works cleanly from any folder.

### Option B: Install as a Python Package
Requires Python 3.11+:

```powershell
git clone https://github.com/Tafsirul22/Computational-Cloning-Designer.git
cd Computational-Cloning-Designer
pip install .
```

Launch the desktop app or CLI from anywhere:

```powershell
ccd        # Launches the PySide6 desktop GUI
ccd-cli    # Launches the interactive terminal designer
```

---

## 2. Quick Start (1-Click Example)

1. Launch **Cloning Designer** (`CloningDesigner.exe` or `ccd`).
2. The bundled **BTE401 TMEM43** example is pre-loaded on startup (or click **Load BTE401 Example** in the top-right bar).
3. Click **`▶ Run Design`** at the bottom of the **Project Setup** panel.
4. Within a few seconds, all 6 pages populate with plasmid maps, ranked enzyme pairs, primers, construct validation checks, host expression CAI, and a downloadable `.docx` report + `.zip` package.

---

## 3. Interface Walkthrough (All 6 Pages)

### 3.1 Project & Overview

![Project & Overview](docs/screenshots/01_project_overview.png)

- **Left Navigation Rail**: Switch between `Project`, `Enzymes`, `Primers`, `Construct`, `Expression`, and `Reports`.
- **Project Setup Panel**:
  - **Target Gene (Insert)**: Enter an NCBI Nucleotide accession (e.g. `NM_024334`) or click **Browse (FASTA / GB / GBK / EMBL)** to select a local sequence file. Optionally specify a **Gene Symbol** and **CDS Span** (`start..end`, 1-based inclusive; leave blank to use the record's annotated CDS).
  - **Vector (Backbone)**: Select a local `.dna` (SnapGene), `.gb`/`.gbk`, `.fasta`, or `.embl` vector file, or enter an NCBI accession.
  - **Cloning Strategy**:
    - **Restriction Cloning**: Leave **Enzymes** blank (`auto`) to let the scoring engine rank all valid pairs, or enter two specific enzymes (e.g. `NdeI, XhoI`).
    - **Overlap Assembly**: Choose `gibson`, `infusion`, `lic`, or `user` and set the homology arm length (default `20 nt`).
  - **Intent & Host**: Configure `N-terminal tag (N-tag)`, `C-terminal tag (C-tag)`, `Keep stop codon`, and the target expression **Host** (`Escherichia coli BL21(DE3)`, `DH5-alpha`, `Saccharomyces cerevisiae`, or `Homo sapiens (HEK293)`).
- **Overview & Validation**:
  - Displays side-by-side circular maps of the **Vector (Before Cloning)** and **Construct (After Cloning)**, a **Design Summary** card (selected enzymes/strategy, construct size, CAI, reading frame status), and a 2-column **Validation** checklist (`PASS` / `FLAG` / `FAIL`).
  - Use **Open Output Folder** or **Open DOCX Report** at the bottom right to inspect generated deliverables.

---

### 3.2 Enzymes

![Enzymes](docs/screenshots/02_enzymes.png)

- **Top Chart**: Visualizes the weighted suitability scores (`0–100`) of the top enzyme pairs. Blue bars passed all mandatory hard filters; grey bars failed at least one hard filter and are never recommended.
- **Ranked Enzyme Pairs Table**: Lists `Rank`, `Pair`, `Score`, `Verdict` (`accepted` or `REJECTED`), `Excised Bp`, `Features Removed`, and the exact `Reason` for acceptance or rejection (e.g., internal insert cut, RBS removal, wrong orientation, outside cassette window).

---

### 3.3 Primers

![Primers](docs/screenshots/03_primers.png)

- **Primer Map**: Base-resolution diagram of anchored forward and reverse primer footprints and 5' cloning tails.
- **Final Primers (5'→3')**: Full sequences ready to order (including enzyme recognition sites and G-07 validated 5' flanking leaders, or vector-homology tails in Overlap mode), total length, annealing `Tm °C` (Primer3 nearest-neighbour), and `GC %`.
- **Top Primer Pairings**: Pairwise `Tm` difference, cross-dimer `Tm`, amplicon length, and pair score.

---

### 3.4 Construct

![Construct](docs/screenshots/04_construct.png)

- **Expression Cassette & Reading Frame**: Shows the vector leader, insert, and vector 3' extension translated codon-by-codon across both cloning junctions.
- **Construct Validation Table**: Detailed status (`PASS` / `FLAG` / `FAIL`) for insert identity, orientation, construct length, open reading frame, N-tag/C-tag fusion, junction sequences, and 5' flanking leader validation (`G-07`).

---

### 3.5 Expression

![Expression](docs/screenshots/05_expression.png)

- **Host Expression Feasibility & Codon Usage (`G-23`)**:
  - **Codon Adaptation Index (CAI)** computed against the selected host's reference codon-usage table (*E. coli*, *S. cerevisiae*, or *H. sapiens*).
  - **Rare codons (`w < 0.10`)** and **rare-codon clusters (`>=2` adjacent)** that may cause ribosomal stalling.
  - **Overall GC / GC3**, **extreme 50 bp GC windows (`<25%` or `>75%`)**, **internal Shine-Dalgarno motifs**, and **homopolymer runs (`>=6 nt`)**.
  - Actionable notes at the bottom (e.g., recommending codon optimization or a rare-tRNA strain such as Rosetta(DE3)).

---

### 3.6 Reports

![Reports](docs/screenshots/06_reports.png)

- Shows the exact file paths of the generated **DOCX Report**, **ZIP Package**, and **Output Folder**, along with the **Data Provenance** table (record identifiers, sources, URLs, retrieval timestamps, SHA-256 checksums, and sequence lengths).

---

## 4. Supported Input Formats

| Input | Supported Formats |
|---|---|
| **Target Gene (Insert)** | NCBI Nucleotide accession (e.g. `NM_024334`), `.gb` / `.gbk` / `.gbff`, `.fasta` / `.fa` / `.fna`, `.embl`, `.dna` |
| **Vector (Backbone)** | SnapGene `.dna`, GenBank `.gb` / `.gbk` / `.gbff`, FASTA `.fasta` / `.fa`, EMBL `.embl`, `.xdna`, `.gck`, or NCBI accession |
| **Saved Configurations** | `request.json` via **Load Config...** / **Save Config...** |

---

## 5. Cloning Strategies & Rules

### Restriction Cloning Hard Filters
A pair is **rejected outright** if it fails any of:
1. **H1**: Must not cut inside the insert CDS.
2. **H2**: Must cut the vector **exactly once** each.
3. **H3**: Both sites must lie inside the inferred expression cassette (promoter/RBS to terminator).
4. **H4**: The two enzymes must leave **incompatible overhangs** (directional cloning).
5. **H5**: The excised fragment must **not** remove a protected vector feature (promoter, operator, RBS, origin, selectable marker, terminator).
6. **H6**: Available from the selected supplier set.

### 5' Flanking Leader Validation (`G-07`)
- When **Leader** is set to `auto` (default in GUI and CLI), the engine selects a balanced, non-homopolymer 5' leader meeting the enzyme's minimum flanking-base requirement (e.g., `6 nt` for `NdeI`/`XhoI`, `8 nt` for `NotI`/`PacI`, conservative `6 nt` fallback) without introducing Dam (`GATC`) or Dcm (`CCWGG`) methylation motifs.

### Overlap Assembly
- Supports **Gibson**, **In-Fusion**, **LIC** (checks G-free chew-back runs), and **USER** geometries.
- Only the vector is cut; amplicon primers carry vector-homology tails, avoiding `G-07` end-cleavage constraints.

---

## 6. Output Package Structure

Every run creates a folder and matching `.zip` archive containing:

| Path | Contents |
|---|---|
| `<project>_report.docx` | Complete formatted report with figures, tables, proposed lab protocol, limitations, and references |
| `figures/` | 6 figures in both `300 dpi PNG` and `SVG` |
| `tables/` | `gene_identification.csv`, `expression_feasibility.csv`, `primer_candidates.csv`, `primer_pairs.csv`, `enzyme_pairs_ranked.csv`, `enzyme_properties.csv`, `construct_validation.csv`, `vector_features.csv`, `provenance.csv` |
| `sequences/` | `*_CDS.fasta`, `*_protein.fasta`, `tailed_amplicon.fasta`, `recombinant_plasmid.fasta` |
| `input/` | Copies of input sequence records and `request.json` for exact reproducibility |
| `MANIFEST.csv` | SHA-256 prefix for every file in the package |

---

## 7. Command-Line Interface (CLI)

```powershell
# Interactive terminal wizard
python run_designer.py

# Run built-in deterministic presets
python run_designer.py --preset bte401-corrected
python run_designer.py --preset bte401

# Replay a saved configuration
python run_designer.py --config path/to/request.json

# Overlap-only standalone primer designer
python engines/assembly/overlap_primer_design.py --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb --mrna tests/marker/fixtures/NM_024334.gb --insertion-point 5130 --resume-at 6673 --homology 20 --engines gibson,lic
```

---

## 8. Scientific Caveats

- Every result is **computational**: this tool models sequence-level design and makes no prediction of wet-lab transformation, ligation, or protein expression outcomes.
- Always confirm double-digest buffer compatibility and star activity against your enzyme supplier's current datasheet, and verify primer specificity with BLAST before ordering.
