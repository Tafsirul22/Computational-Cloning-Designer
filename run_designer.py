#!/usr/bin/env python3
"""Computational Cloning Designer — interactive entry point.

    python run_designer.py                     # ask for everything
    python run_designer.py --preset bte401     # the marker case, no prompts
    python run_designer.py --config run.json   # replay a saved run

Produces a single zip containing the report, figures, tables, sequences and a
provenance manifest.
"""

from __future__ import annotations

import argparse
import sys
import traceback
from pathlib import Path

from ccd import SOFTWARE
from ccd.inputs import CloningRequest, prompt_for_request
from ccd.pipeline import run

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "tests" / "marker" / "fixtures"

# Presets point at the bundled records rather than at a bare accession, so a
# preset run is deterministic and needs no network. Type an accession at the
# interactive prompt instead to retrieve a record live from NCBI.
PRESETS = {
    "bte401": CloningRequest(
        project_name="BTE401_TMEM43_cloning",
        gene_symbol="TMEM43", organism="Homo sapiens",
        accession=str(FIXTURES / "NM_024334.gb"),
        vector_name="pET-28a(+) derivative",
        vector_file=str(FIXTURES / "OL989372_pET28a_derivative.gb"),
        forward_enzyme="XbaI", reverse_enzyme="XhoI",
        keep_native_stop=True, course="BTE401",
    ),
    "bte401-corrected": CloningRequest(
        project_name="BTE401_TMEM43_corrected",
        gene_symbol="TMEM43", organism="Homo sapiens",
        accession=str(FIXTURES / "NM_024334.gb"),
        vector_name="pET-28a(+) derivative",
        vector_file=str(FIXTURES / "OL989372_pET28a_derivative.gb"),
        forward_enzyme="", reverse_enzyme="",
        keep_native_stop=False, course="BTE401",
    ),
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--preset", choices=sorted(PRESETS),
                    help="run a stored configuration without prompting")
    ap.add_argument("--config", type=Path,
                    help="replay a saved request.json")
    ap.add_argument("--outdir", default=None,
                    help="output root (overrides --preset/--config; seeds prompt default in interactive mode)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    if args.config:
        req = CloningRequest.from_json(args.config)
        if args.outdir:
            req.outdir = args.outdir
    elif args.preset:
        req = PRESETS[args.preset]
        if args.outdir:
            req.outdir = args.outdir
    else:
        defaults = (CloningRequest(outdir=args.outdir)
                    if args.outdir else CloningRequest())
        req = prompt_for_request(defaults)

    if not req.vector_file:
        print("\n  Note: no vector file given. Insert-side analysis will run,"
              "\n  and every vector-dependent result will be reported as"
              "\n  unavailable rather than guessed.\n")

    progress = (lambda *a, **k: None) if args.quiet else print
    print(f"\n{SOFTWARE}")
    print(f"Project: {req.project_name}\n")

    try:
        result = run(req, progress=progress)
    except Exception:                                   # noqa: BLE001
        traceback.print_exc()
        print("\n  Run failed. Nothing was published.", file=sys.stderr)
        return 1

    print("\n" + "=" * 70)
    print("  DONE")
    print("=" * 70)
    print(f"  package : {result['zip']}")
    print(f"  report  : {result['report'].name}")
    print(f"  folder  : {result['outdir']}")
    if result["chosen_pair"]:
        verdict = "accepted" if result["chosen_passed"] else "REJECTED"
        print(f"  enzymes : {result['chosen_pair']}  [{verdict}]")
    if result["construct_len"]:
        print(f"  construct: {result['construct_len']:,} bp")
    if result["failed_checks"]:
        print("  failed construct checks: "
              + ", ".join(result["failed_checks"]))
    for b in result["blocking"]:
        print(f"  unresolved: {b}")
    print("=" * 70 + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
