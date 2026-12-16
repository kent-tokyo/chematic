#!/usr/bin/env python3
"""Compare MmcifStructure.sasa with FreeSASA on the same atoms.

For each mmCIF file the polymer atoms of the first model (first alternate
location, hydrogens left out) are measured by chematic. FreeSASA then
measures the same coordinates twice:

* ``same_radii``: ``freesasa.calcCoord`` with chematic's radii, Shrake-Rupley,
  the same point count and probe (algorithm parity);
* radius parity: FreeSASA's default classifier radius for every atom it
  types, against the radius chematic used.

A file chematic refuses (for example a polymer selection with no atoms)
is recorded with its error and does not count as a match.

Usage: mmcif_sasa_freesasa.py --output out.json FILE.cif[.gz] ...
"""

from __future__ import annotations

import argparse
import gzip
import json
import platform
import subprocess
import sys
from pathlib import Path

import chematic
import freesasa


def read(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return handle.read()


def compare(path: Path, points: int, probe: float) -> dict:
    structure = chematic.MmcifStructure.from_text(read(path))
    document = structure.document()
    model = structure.model_numbers()[0]
    selection = structure.select(kind="polymer", model=model, first_alt=True)
    result = structure.sasa(selection, probe_radius=probe, sphere_points=points)
    atoms = result["atoms"]
    coords: list[float] = []
    for atom in atoms:
        record = document["atoms"][atom["atom_index"]]
        coords += [record["x"], record["y"], record["z"]]
    params = freesasa.Parameters(
        {"algorithm": freesasa.ShrakeRupley, "n-points": points, "probe-radius": probe}
    )
    reference = freesasa.calcCoord(coords, [a["radius"] for a in atoms], params)
    diffs = [abs(reference.atomArea(k) - a["area"]) for k, a in enumerate(atoms)]
    classifier = freesasa.Classifier()
    typed = radius_mismatch = 0
    for atom in atoms:
        record = document["atoms"][atom["atom_index"]]
        expected = classifier.radius(record["res_name"], record["label_atom_id"] or record["atom_name"])
        if expected > 0:
            typed += 1
            if abs(expected - atom["radius"]) > 1e-12 or atom["radius_source"] != "protor":
                radius_mismatch += 1
        elif atom["radius_source"] != "element":
            radius_mismatch += 1
    return {
        "file": path.name,
        "model": model,
        "atoms": len(atoms),
        "skipped_hydrogens": len(result["skipped_hydrogens"]),
        "chematic_total": result["total"],
        "freesasa_same_radii_total": reference.totalArea(),
        "max_atom_area_difference": max(diffs, default=0.0),
        "freesasa_typed_atoms": typed,
        "element_radius_atoms": sum(a["radius_source"] == "element" for a in atoms),
        "radius_mismatches": radius_mismatch,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("files", nargs="*", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--points", type=int, default=100)
    parser.add_argument("--probe", type=float, default=1.4)
    parser.add_argument("--one", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    freesasa.setVerbosity(freesasa.silent)
    if args.one is not None:
        try:
            row = compare(args.one, args.points, args.probe)
        except Exception as error:  # noqa: BLE001 - every refusal is recorded
            row = {"file": args.one.name, "refused": f"{type(error).__name__}: {error}"}
        print(json.dumps(row))
        return 0
    rows = []
    for path in args.files:
        # One child process per file: a crash in either library is recorded
        # against that file instead of ending the run.
        child = subprocess.run(
            [sys.executable, __file__, "--one", str(path), "--points", str(args.points),
             "--probe", str(args.probe)],
            capture_output=True, text=True, check=False,
        )
        if child.returncode == 0 and child.stdout.strip():
            row = json.loads(child.stdout.strip().splitlines()[-1])
        else:
            tail = (child.stderr.strip().splitlines() or [""])[-1]
            row = {"file": path.name, "refused": f"exit {child.returncode}: {tail}"}
        print(json.dumps(row), flush=True)
        rows.append(row)
    report = {
        "schema": "chematic.mmcif-sasa-freesasa.v1",
        "versions": {"chematic": chematic.__version__, "python": platform.python_version()},
        "options": {"sphere_points": args.points, "probe_radius": args.probe},
        "rows": rows,
    }
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    measured = [r for r in rows if "refused" not in r]
    passed = all(r["max_atom_area_difference"] <= 1e-9 and r["radius_mismatches"] == 0 for r in measured)
    print(f"SUMMARY files={len(rows)} measured={len(measured)} refused={len(rows) - len(measured)} "
          f"atoms={sum(r['atoms'] for r in measured)} "
          f"max_atom_area_difference={max((r['max_atom_area_difference'] for r in measured), default=0.0)} "
          f"radius_mismatches={sum(r['radius_mismatches'] for r in measured)} pass={passed}")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
