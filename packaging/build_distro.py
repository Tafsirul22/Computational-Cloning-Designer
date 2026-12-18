"""Build the standalone Windows distribution (PyInstaller + portable ZIP)."""

from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "packaging"
DIST_DIR = ROOT / "dist" / "CloningDesigner"
RELEASE_DIR = ROOT / "release"
VERSION = "0.2.0"


def main() -> int:
    print("Building CloningDesigner with PyInstaller...")
    cmd = [
        sys.executable, "-m", "PyInstaller",
        "--noconfirm", "--clean",
        "--distpath", str(ROOT / "dist"),
        "--workpath", str(ROOT / "build"),
        str(PKG / "ccd.spec"),
    ]
    subprocess.run(cmd, cwd=str(PKG), check=True)

    exe = DIST_DIR / "CloningDesigner.exe"
    if not exe.exists():
        raise FileNotFoundError(f"Expected executable not found: {exe}")

    RELEASE_DIR.mkdir(parents=True, exist_ok=True)
    zip_base = RELEASE_DIR / f"CloningDesigner-v{VERSION}-win64"
    zip_path = Path(shutil.make_archive(str(zip_base), "zip", str(ROOT / "dist"), "CloningDesigner"))

    sha = hashlib.sha256(zip_path.read_bytes()).hexdigest()
    (RELEASE_DIR / "SHA256SUMS.txt").write_text(
        f"{sha}  {zip_path.name}\n", encoding="utf-8"
    )
    print(f"Built exe : {exe}")
    print(f"Built zip : {zip_path} ({zip_path.stat().st_size / (1024*1024):.1f} MB)")
    print(f"SHA-256   : {sha}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
