"""Shared fixtures. Keeps network out of the default test run."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "tests" / "marker" / "fixtures"

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def marker():
    """The stdlib-only marker harness."""
    return _load("check_bte401_marker",
                 ROOT / "tests" / "marker" / "check_bte401_marker.py")


@pytest.fixture(scope="session")
def overlap():
    """The overlap primer designer (needs Biopython)."""
    return _load("overlap_primer_design",
                 ROOT / "engines" / "assembly" / "overlap_primer_design.py")


@pytest.fixture(scope="session")
def fixtures_dir() -> Path:
    return FIXTURES


# accession -> (gene, cds_start, cds_end, cds_len, protein_len, stop_codon)
GENE_CASES = {
    "NM_024334": ("TMEM43", 143, 1345, 1203, 400, "TGA"),
    "NM_002046": ("GAPDH", 77, 1084, 1008, 335, "TAA"),
    "NM_000546": ("TP53", 143, 1324, 1182, 393, "TGA"),
    "NM_000207": ("INS", 60, 392, 333, 110, "TAG"),
    "NM_021064": ("H2AC11", 30, 422, 393, 130, "TAA"),
}


@pytest.fixture(scope="session")
def gene_cases():
    return GENE_CASES
