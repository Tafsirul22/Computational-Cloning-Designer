# Changelog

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
