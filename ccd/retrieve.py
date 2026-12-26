"""NCBI retrieval with provenance, caching and rate limiting."""

from __future__ import annotations

import hashlib
import re
import time
import urllib.request
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path

from Bio import SeqIO

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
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


# --------------------------------------------------------------------------
# Resolving a gene name to an mRNA
# --------------------------------------------------------------------------
# Asking for an accession assumes the user already knows which record they
# want. A gene symbol and a species is what people actually have, so the
# designer resolves it: the search is restricted to RefSeq mRNA, which gives
# a curated, spliced transcript rather than genomic DNA. That matters here --
# a genomic record carries introns, and a bacterial host cannot splice them,
# so cloning genomic sequence into an expression vector produces nothing.


@dataclass
class GeneHit:
    accession: str
    title: str
    length: int

    @property
    def is_curated(self) -> bool:
        """NM_ is a curated RefSeq transcript; XM_ is model-predicted."""
        return self.accession.startswith("NM_")


def _get(url: str) -> str:
    _throttle()
    req = urllib.request.Request(url, headers={"User-Agent": TOOL})
    with urllib.request.urlopen(req, timeout=60) as fh:
        return fh.read().decode("utf-8", "replace")


def find_mrna(gene_symbol: str, organism: str, *, api_key: str = "",
              retmax: int = 20) -> tuple[list[GeneHit], str]:
    """Candidate RefSeq mRNAs for a gene symbol in a species, best first.

    Returns the candidates and the query used, so the report can show how the
    record was chosen rather than presenting it as a given.
    """
    import xml.etree.ElementTree as ET
    from urllib.parse import quote_plus

    key = f"&api_key={api_key}" if api_key else ""
    base = f'{gene_symbol}[Gene Name] AND "{organism}"[Organism]'

    # Curated transcripts are asked for separately rather than filtered out
    # of a mixed result. A gene with many predicted variants can push its one
    # NM_ record past the result window, and sorting afterwards cannot
    # recover what the search never returned -- NR4A1 came back as a
    # PREDICTED XM_ transcript exactly that way.
    attempts = [
        (f'{base} AND biomol_mrna[PROP] AND srcdb_refseq_known[PROP]',
         "curated RefSeq mRNA"),
        (f'{base} AND biomol_mrna[PROP] AND srcdb_refseq[PROP]',
         "any RefSeq mRNA, including model-predicted"),
    ]
    ids, term = [], attempts[0][0]
    for query, _label in attempts:
        url = (f"{ESEARCH}?db=nuccore&retmax={retmax}&term={quote_plus(query)}"
               f"&tool={TOOL}{key}")
        ids = ET.fromstring(_get(url)).findall(".//Id")
        term = query
        if ids:
            break
    if not ids:
        return [], term
    uids = ",".join(i.text for i in ids if i.text)
    summ = _get(f"{ESUMMARY}?db=nuccore&id={uids}&tool={TOOL}{key}")
    hits: list[GeneHit] = []
    for doc in ET.fromstring(summ).findall(".//DocSum"):
        vals = {it.get("Name"): (it.text or "")
                for it in doc.findall("Item")}
        acc = vals.get("AccessionVersion") or vals.get("Caption") or ""
        if not acc:
            continue
        try:
            length = int(vals.get("Length") or 0)
        except ValueError:
            length = 0
        hits.append(GeneHit(accession=acc, title=vals.get("Title", ""),
                            length=length))
    # Curated transcripts first; among equals the lowest accession number,
    # which is the canonical one rather than a later variant.
    def _rank(h: GeneHit) -> tuple:
        try:
            num = int(h.accession.split("_")[1].split(".")[0])
        except (IndexError, ValueError):
            num = 10 ** 12
        return (0 if h.is_curated else 1, num)

    hits.sort(key=_rank)
    return hits, term


def fetch_mrna_by_gene(gene_symbol: str, organism: str, cache_dir: Path,
                       api_key: str = "") -> tuple[Path, Provenance,
                                                   list[GeneHit]]:
    """Resolve a gene symbol and species, then fetch the chosen transcript."""
    hits, term = find_mrna(gene_symbol, organism, api_key=api_key)
    if not hits:
        # Bacteria and archaea have no mRNA RefSeq records: their genes are
        # annotated on the genome. Handing back a 4.6 Mb genome instead would
        # be worse than stopping, so say what to do. They have no introns
        # either, so the genomic CDS is the coding sequence.
        raise LookupError(
            f"no RefSeq mRNA record exists for {gene_symbol!r} in "
            f"{organism!r}. Prokaryotes are annotated on the genome rather "
            f"than as separate mRNAs, so for a bacterial gene give the CDS "
            f"accession or a GenBank file directly -- it needs no splicing. "
            f"For a eukaryote, check the official gene symbol and the "
            f"species name. Query used: {term}")
    path, prov = fetch_genbank(hits[0].accession, cache_dir, api_key)
    return path, prov, hits


# ---------------------------------------------------------------- bare FASTA

ACCESSION_RE = re.compile(r"^([A-Z]{1,2}_?\d{5,})(?:\.(\d+))?$")


def longest_orf(seq: str) -> tuple[int, int] | None:
    """The longest ATG..stop open reading frame, as a 1-based inclusive span.

    Only ever used to make an error message actionable. A transcript's longest
    ORF is usually its real coding sequence, but "usually" is not good enough
    to build a construct on, so this suggests and never decides.
    """
    s = seq.upper().replace("U", "T")
    stops = {"TAA", "TAG", "TGA"}
    best: tuple[int, int] | None = None
    for frame in range(3):
        start = None
        for i in range(frame, len(s) - 2, 3):
            codon = s[i:i + 3]
            if start is None:
                if codon == "ATG":
                    start = i
            elif codon in stops:
                if best is None or (i + 3 - start) > (best[1] - best[0] + 1):
                    best = (start + 1, i + 3)
                start = None
    return best


def annotate_if_bare(record, cache_dir: Path, api_key: str = ""):
    """Give an unannotated record its annotation back, where that is possible.

    A FASTA file carries no features at all -- not the CDS, not the exons,
    nothing. The sequence is identical to the GenBank record it came from, and
    its header usually still names the accession, so the annotation is one
    fetch away. Asking the user to type coordinates they would have to look up
    on NCBI anyway is work the tool can do itself.

    The fetched record is accepted only if its sequence is identical to the one
    in hand. A different version of the same accession can differ by an indel,
    which would shift every coordinate and silently truncate the protein.

    Returns (record, note). The record is unchanged when it already had a CDS,
    when the id is not an accession, or when anything about the fetch fails --
    callers get a note explaining which, never an exception.
    """
    if any(f.type == "CDS" for f in record.features):
        return record, ""
    m = ACCESSION_RE.match((record.id or "").strip())
    if not m:
        return record, (f"{record.id!r} is not an NCBI accession, so the "
                        f"annotation cannot be looked up")
    accession = record.id.strip()
    try:
        path, _ = fetch_genbank(accession, cache_dir, api_key)
        fetched = SeqIO.read(str(path), "genbank")
    except Exception as exc:                        # network, parse, 404
        return record, f"could not fetch {accession} from NCBI ({exc})"
    if not any(f.type == "CDS" for f in fetched.features):
        return record, f"the GenBank record for {accession} has no CDS either"
    if str(fetched.seq).upper() != str(record.seq).upper():
        return record, (
            f"the sequence in the file is not identical to GenBank "
            f"{accession} ({len(record.seq):,} bp here, "
            f"{len(fetched.seq):,} bp there), so its coordinates would not "
            f"apply; give the CDS span explicitly")
    return fetched, (f"the file carried no annotation; took the CDS and "
                     f"features from GenBank {accession}, whose sequence is "
                     f"identical")
