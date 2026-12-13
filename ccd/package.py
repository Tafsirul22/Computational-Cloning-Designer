"""Write the tables and zip the deliverable."""

from __future__ import annotations

import csv
import json
import zipfile
from pathlib import Path


def write_csv(path: Path, rows: list[dict], fieldnames=None) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return path
    fieldnames = fieldnames or list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return path


def write_json(path: Path, obj) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=str), encoding="utf-8")
    return path


def write_fasta(path: Path, name: str, seq: str, width: int = 70) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "\n".join(seq[i:i + width] for i in range(0, len(seq), width))
    path.write_text(f">{name}\n{body}\n", encoding="utf-8")
    return path


def make_zip(root: Path, zip_path: Path) -> Path:
    """Zip the whole output tree, preserving relative paths."""
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.rglob("*")):
            if p.is_file() and p.resolve() != zip_path.resolve():
                z.write(p, p.relative_to(root.parent))
    return zip_path


def manifest(root: Path) -> list[dict]:
    import hashlib
    rows = []
    for p in sorted(root.rglob("*")):
        if p.is_file():
            rows.append({
                "file": str(p.relative_to(root)).replace("\\", "/"),
                "bytes": p.stat().st_size,
                "sha256": hashlib.sha256(p.read_bytes()).hexdigest()[:16],
            })
    return rows
