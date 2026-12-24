<div align="center">

<img src="ccd/gui/assets/icon.png" alt="Cloning Designer" width="88" />

# Computational Cloning Designer

### **Sequence-Verified Restriction & Overlap Cloning — From Accession to DOCX Report.**

**A local-first desktop & CLI workstation for traceable, sequence-level molecular cloning: CDS retrieval & QC, multi-format vector loading (`.dna`, `.gb`, `.fasta`, `.embl`), hard-filtered enzyme selection, G-07 flanking-leader validation, Gibson/In-Fusion/LIC/USER overlap assembly, host CAI expression feasibility, and publication-ready DOCX + ZIP deliverables.**

[![Version](https://img.shields.io/badge/Version-v0.2.1-2e7d32?style=for-the-badge)](CHANGELOG.md) [![Python](https://img.shields.io/badge/Python-3.11%2B-0ea5e9?style=for-the-badge&logo=python&logoColor=white)](pyproject.toml) [![GUI](https://img.shields.io/badge/Desktop_UI-PySide6-16a34a?style=for-the-badge)](ccd/gui/app.py) [![Tests](https://img.shields.io/badge/Tests-215_Passing-15803d?style=for-the-badge)](TEST_REPORT.md) [![License](https://img.shields.io/badge/License-MIT-38bdf8?style=for-the-badge)](LICENSE)

[![Download](https://img.shields.io/badge/Download-Latest_Release_(Windows_.zip)-2563eb?style=for-the-badge&logo=github&logoColor=white)](https://github.com/Tafsirul22/Computational-Cloning-Designer/releases/latest)

**[Download Latest Release](https://github.com/Tafsirul22/Computational-Cloning-Designer/releases/latest) · [User Manual](USER_MANUAL.md) · [Examples Gallery](examples/README.md) · [Audit & Gap Register](AUDIT.md) · [Security Policy](SECURITY.md) · [Contributing](CONTRIBUTING.md) · [Disclaimer](DISCLAIMER.md)**

</div>

---

> [!IMPORTANT]
> **Computational Design Only:** This tool models sequence-level cloning designs and makes **no** prediction of experimental wet-lab outcomes. Read the [legal and scientific disclaimer](DISCLAIMER.md).  
> Always install from the official repository: [Tafsirul22/Computational-Cloning-Designer](https://github.com/Tafsirul22/Computational-Cloning-Designer).

<div align="center">
<img src="docs/screenshots/01_project_overview.png" alt="Computational Cloning Designer — Project & Overview" width="960" />

*Desktop GUI (`ccd`) showing `TMEM43` into `pET-28a(+)` (`NdeI + XhoI`, `6,493 bp`, all construct checks `PASS`). See [USER_MANUAL.md](USER_MANUAL.md) for screenshots of all 6 pages.*
</div>

<br />

<table>
<tr>
<td width="33%" valign="top">

### Hard-Filtered Enzyme Engine
Rejects any pair that cuts the insert, cuts the vector more than once, sits outside the expression cassette, ligates backwards, or excises a protected feature (such as the RBS in `G-01`).

</td>
<td width="33%" valign="top">

### Multi-Format & Overlap Ready
Loads SnapGene `.dna`, GenBank `.gb/.gbk`, FASTA, EMBL, or NCBI accessions. Supports both **Restriction Cloning** (with curated `G-07` 5' leader validation) and **Overlap Assembly** (Gibson, In-Fusion, LIC, USER).

</td>
<td width="33%" valign="top">

### Reproducible & Installable
Every run outputs a checksummed `MANIFEST.csv`, `request.json`, 300 dpi PNG/SVG figures, CSV tables (including host CAI expression QC), FASTAs, and a `.docx` report — available as a `pip` package or standalone `.exe`.

</td>
</tr>
</table>

---

## Quick Start

### 1. Standalone Windows App (No Python Required)
Download `CloningDesigner-v0.2.2-win64.zip` from Releases, extract, and launch **`CloningDesigner.exe`**.

Working with an AI assistant? The **Reports** tab has a *Using this app with an
AI agent* box: one click copies a brief that tells your assistant what the app
expects, how to read its output, and which mistakes it cannot catch for you.
The same text ships as `FOR_YOUR_AI_AGENT.md` next to the executable.

### 2. Install via `pip`
```powershell
git clone https://github.com/Tafsirul22/Computational-Cloning-Designer.git
cd Computational-Cloning-Designer
pip install .

ccd        # Launch Desktop GUI
ccd-cli    # Launch Interactive CLI
```

### 3. Run Deterministic Presets (CLI)
```powershell
python run_designer.py --preset bte401-corrected
python run_designer.py --preset bte401
python run_designer.py --config path/to/request.json
```

---

## Build & Harden Distribution

Build the standalone Windows bundle (`dist/CloningDesigner/CloningDesigner.exe`) and portable archive (`release/CloningDesigner-v0.2.2-win64.zip` + `SHA256SUMS.txt`):

```powershell
python packaging/build_distro.py

# Optional: apply BLA Counter-REA hardening to the release bundle
python packaging/build_distro.py --harden
```

---

## Verification & Marker Harness

```powershell
# Full unit, integration, negative, and GUI test suite (217 tests)
python -m pytest

# Scientific dual-fixture marker harness (expected: PASS 20, FAIL 1, BLOCK 0, FLAG 2)
python tests/marker/check_bte401_marker.py --mrna tests/marker/fixtures/NM_024334.gb --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb
```

---

## Documentation

| Document | Purpose |
|---|---|
| [USER_MANUAL.md](USER_MANUAL.md) | Complete step-by-step guide with screenshots of all 6 GUI pages |
| [examples/README.md](examples/README.md) | Pre-computed example packages (`BTE401_TMEM43_corrected`, `BTE401_TMEM43_cloning`, `TP53_pET28a`) |
| [AUDIT.md](AUDIT.md) | Scientific audit and gap register (`G-01`–`G-23`) |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development setup and PR guidelines |
| [SECURITY.md](SECURITY.md) | Release verification and Counter-REA hardening policy |
| [CHANGELOG.md](CHANGELOG.md) | Release history |
