"""Build the standalone Windows distribution (PyInstaller + portable ZIP)."""

from __future__ import annotations

import argparse
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "packaging"
DIST_DIR = ROOT / "dist" / "CloningDesigner"
RELEASE_DIR = ROOT / "release"
VERSION = "0.2.1"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build standalone CloningDesigner distribution.")
    ap.add_argument("--harden", action="store_true",
                    help="Run Counter-REA hardening (npx bla-agents harden) on the built dist folder.")
    args = ap.parse_args(argv)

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

    if args.harden:
        print("Running BLA Counter-REA hardening on dist/CloningDesigner...")
        subprocess.run(
            ["npx", "-y", "bla-agents@3.10.14", "harden", str(DIST_DIR)],
            cwd=str(ROOT),
            check=True,
        )

    # Ship the agent brief in plain sight, next to the executable, so it is
    # readable without launching the app. Same text the Reports page shows.
    sys.path.insert(0, str(ROOT))
    from ccd.agent_brief import AGENT_BRIEF
    (DIST_DIR / "FOR_YOUR_AI_AGENT.md").write_text(AGENT_BRIEF, encoding="utf-8")
    print("Wrote     : FOR_YOUR_AI_AGENT.md")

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
