"""The frozen build must carry what the code imports lazily.

This exists because of a bug that no other test could see. `dnachisel`
powers the domestication rung and is imported inside the function that uses
it, so nothing imports it at start-up. The spec collected the package itself
but not the three modules dnachisel imports at its own module level, so the
packaged app raised ImportError the first time a site had to be removed --
reported politely as "dnachisel is not installed", with domestication simply
gone. Every test passed, because tests run from source where pip has already
installed everything.

So these tests read the PyInstaller spec as text and check the declarations,
rather than checking behaviour that only differs once frozen.
"""

from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = ROOT / "packaging" / "ccd.spec"

# Imported inside a function, so start-up never reveals them missing.
LAZY_PACKAGES = ("dnachisel", "python_codon_tables")


def _spec_text() -> str:
    return SPEC.read_text(encoding="utf-8")


def test_the_spec_exists_and_is_readable():
    assert SPEC.exists(), SPEC


@pytest.mark.parametrize("pkg", LAZY_PACKAGES)
def test_lazily_imported_packages_are_declared(pkg):
    text = _spec_text()
    assert pkg in text, (
        f"{pkg} is imported at runtime but never named in the spec, so a "
        f"frozen build will not contain it")


def test_codon_tables_data_is_collected_not_just_the_module():
    """python_codon_tables ships its tables as data files. Collecting only
    the module gives an import that works and a lookup that fails."""
    text = _spec_text()
    assert 'collect_data_files("python_codon_tables")' in text


# dnachisel imports these unconditionally and nothing else in the project
# pulls them in. Scanning its full import graph over-reports badly: optional
# extras (geneblocks, pdf_reports, sequenticon) sit behind guards and are not
# installed, while numpy and friends arrive via matplotlib anyway.
DNACHISEL_RUNTIME_DEPS = ("flametree", "proglog", "docopt")


def _pyz_modules() -> set[str]:
    """Module names inside the frozen build's PYZ archive.

    Looking for these as files under _internal/ finds nothing and means
    nothing: PyInstaller writes a package there only when it has data files
    to place, and puts pure-Python modules in the PYZ embedded in the exe.
    Checking the wrong one of those two is how a healthy build gets reported
    as broken.
    """
    exe = ROOT / "dist" / "CloningDesigner" / "CloningDesigner.exe"
    if not exe.exists():
        pytest.skip("no built distribution; run packaging/build_distro.py")
    try:
        from PyInstaller.archive.readers import (CArchiveReader,
                                                 ZlibArchiveReader)
    except ImportError:                                  # pragma: no cover
        pytest.skip("PyInstaller is not installed")
    import tempfile
    arch = CArchiveReader(str(exe))
    blob = arch.extract("PYZ.pyz")
    if not isinstance(blob, bytes):
        blob = blob[1]
    with tempfile.TemporaryDirectory() as td:
        pyz = Path(td) / "PYZ.pyz"
        pyz.write_bytes(blob)
        return set(ZlibArchiveReader(str(pyz)).toc)


def test_the_runtime_dependencies_are_inside_the_frozen_build():
    mods = _pyz_modules()
    missing = [n for n in DNACHISEL_RUNTIME_DEPS if n not in mods]
    assert not missing, (
        f"the frozen build lacks {missing}, which importing dnachisel "
        f"requires. Because dnachisel is imported inside the function that "
        f"uses it, the app would start cleanly and then report the library "
        f"as not installed the first time a site had to be removed")


def test_the_domestication_engine_itself_is_in_the_frozen_build():
    mods = _pyz_modules()
    assert "dnachisel" in mods
    assert "dnachisel.DnaOptimizationProblem" in mods
    assert "python_codon_tables" in mods
    assert "ccd.domesticate" in mods


def test_the_three_known_offenders_are_named_explicitly():
    text = _spec_text()
    for name in DNACHISEL_RUNTIME_DEPS:
        assert f'"{name}"' in text, name


def test_the_biopython_pin_is_still_documented():
    """The REBASE snapshot decides which enzymes are offered and which
    supplier each is attributed to. A silent bump changes the designs."""
    reqs = (ROOT / "requirements.txt").read_text(encoding="utf-8")
    line = next(l for l in reqs.splitlines() if l.startswith("biopython"))
    assert "==" in line, "biopython must stay pinned, not floated"
    assert "PINNED" in reqs or "REBASE" in reqs
