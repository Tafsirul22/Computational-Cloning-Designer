"""NCBI retrieval with provenance, caching and rate limiting."""

from __future__ import annotations

import hashlib
import time
import urllib.request
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path

from Bio import SeqIO

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "computational-cloning-designer"
MIN_INTERVAL = 0.4          # NCBI allows 3 requests/s without an API key

_last_call = 0.0


@dataclass
class Provenance:
    identifier: str
    source: str
    url: str
    retrieved_at: str
    checksum: str
    length: int
    local_path: str

    def as_dict(self) -> dict:
        return asdict(self)


def _throttle() -> None:
    global _last_call
    wait = MIN_INTERVAL - (time.time() - _last_call)
    if wait > 0:
        time.sleep(wait)
    _last_call = time.time()


def fetch_genbank(accession: str, cache_dir: Path,
                  api_key: str = "") -> tuple[Path, Provenance]:
    """Fetch a GenBank record, caching by accession. No personal identifier is
    sent: only the tool name, and an API key if the user supplies one."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"{accession}.gb"
    url = (f"{EUTILS}?db=nuccore&id={accession}&rettype=gb&retmode=text"
           f"&tool={TOOL}" + (f"&api_key={api_key}" if api_key else ""))
    if not path.exists():
        _throttle()
        with urllib.request.urlopen(url, timeout=60) as resp:  # noqa: S310
            path.write_bytes(resp.read())
    return path, provenance_for(path, accession, url)


_EXT_FORMAT = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".gbff": "genbank",
    ".genbank": "genbank",
    ".dna": "snapgene",
    ".embl": "embl",
    ".emb": "embl",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".fas": "fasta",
    ".xdna": "xdna",
    ".gck": "gck",
}


def detect_format(path: Path) -> str:
    """Infer a Biopython SeqIO format from extension, falling back to content sniffing."""
    fmt = _EXT_FORMAT.get(path.suffix.lower())
    if fmt:
        return fmt
    head = path.read_bytes()[:64]
    if head.startswith(b"\t") and b"SnapGene" in head:
        return "snapgene"
    text_head = head.decode("ascii", errors="ignore").lstrip()
    if text_head.startswith("LOCUS"):
        return "genbank"
    if text_head.startswith(">"):
        return "fasta"
    if text_head.startswith("ID   "):
        return "embl"
    return "genbank"


def read_sequence(path: Path):
    """Read a sequence record from GenBank, SnapGene (.dna), FASTA, EMBL, xdna, or gck."""
    fmt = detect_format(path)
    rec = SeqIO.read(path, fmt)
    if not rec.id or rec.id in ("<unknown id>", "."):
        rec.id = path.stem
    if fmt == "snapgene" and "topology" not in rec.annotations:
        rec.annotations["topology"] = "circular"
    return rec


def provenance_for(path: Path, identifier: str, url: str = "",
                   source: str = "NCBI Nucleotide") -> Provenance:
    rec = read_sequence(path)
    seq = str(rec.seq).upper()
    return Provenance(
        identifier=rec.id or identifier,
        source=source,
        url=url or f"https://www.ncbi.nlm.nih.gov/nuccore/{identifier}",
        retrieved_at=datetime.fromtimestamp(
            path.stat().st_mtime, timezone.utc).isoformat(timespec="seconds"),
        checksum="sha256:" + hashlib.sha256(seq.encode()).hexdigest()[:16],
        length=len(seq),
        local_path=str(path),
    )


def _looks_like_path(value: str) -> bool:
    p = Path(value)
    return p.suffix.lower() in _EXT_FORMAT or "/" in value or "\\" in value


def load_or_fetch(accession_or_path: str, cache_dir: Path,
                  api_key: str = "") -> tuple[object, Provenance]:
    """Accept a local sequence file (.gb, .dna, .fasta, .embl, ...) or an NCBI accession."""
    p = Path(accession_or_path)
    if p.exists():
        fmt = detect_format(p)
        return read_sequence(p), provenance_for(
            p, p.stem, url="", source=f"user-supplied {fmt} file")
    if _looks_like_path(accession_or_path):
        raise FileNotFoundError(f"Sequence file not found: {accession_or_path}")
    path, prov = fetch_genbank(accession_or_path, cache_dir, api_key)
    return read_sequence(path), prov
