#!/usr/bin/env python3
"""Check chematic's XSF/AXSF reader and writer against ASE and Open Babel.

Corpus (written to --cache, not committed):

* ASE-written files: bulk crystals, a slab, a nanotube (polymer),
  molecules, and multi-frame AXSF animations with forces;
* public XSF files from GitHub (raw URLs below), each recorded with its
  SHA-256.

Per file: chematic reads it; write -> read gives the same record; every
frame's atomic numbers, positions, cell and forces agree with ASE's
``ase.io.read(..., index=":")`` to 1e-6; Open Babel 3.1 (``obabel -ixsf``)
gives the same atomic numbers and positions of the first frame to 1e-5 A
(Open Babel reads the first AXSF frame).

Usage:
    cargo build --release -p chematic-mol --example xsf_probe
    python3 scripts/validation/xsf_files.py --cache /tmp/xsf [--obabel PATH]
"""
import argparse
import hashlib
import json
import pathlib
import subprocess
import sys
import urllib.request

import numpy as np

PROBE = "target/release/examples/xsf_probe"
PUBLIC = [
    "https://raw.githubusercontent.com/pranabdas/espresso/main/src/fe/fe.xsf",
    "https://raw.githubusercontent.com/unlhcc/job-examples/master/fleur/struct.xsf",
    "https://raw.githubusercontent.com/rwexler/gcmc/master/structure.xsf",
] + [
    "https://raw.githubusercontent.com/giovannipizzi/SchrPoisson-2DMaterials/master/docs/img/example.xsf",
    "https://raw.githubusercontent.com/uthpalaherath/MatSciScripts/master/.xsf",
]


def ase_corpus(cache):
    from ase.build import bulk, fcc111, molecule, nanotube
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write

    rng = np.random.default_rng(20261130)
    items = {
        "nacl.xsf": bulk("NaCl", "rocksalt", a=5.64),
        "si.xsf": bulk("Si", "diamond", a=5.43),
        "cu_slab.xsf": fcc111("Cu", size=(2, 2, 3), vacuum=7.0),
        "cnt.xsf": nanotube(4, 4, length=2),
        "benzene.xsf": molecule("C6H6"),
        "ethanol.xsf": molecule("CH3CH2OH"),
    }
    paths = []
    for atoms in items.values():
        if atoms.pbc.any():
            atoms.pbc = True  # ASE writes only fully periodic or molecular XSF
            if atoms.cell.rank < 3:
                atoms.cell[2, 2] = atoms.cell[2, 2] or 10.0
    for name, atoms in items.items():
        path = cache / name
        write(path, atoms, format="xsf")
        paths.append(path)
    for name, base in (("water_md.axsf", molecule("H2O")), ("si_md.axsf", bulk("Si", cubic=True))):
        frames = []
        for _ in range(4):
            frame = base.copy()
            frame.positions += rng.normal(scale=0.05, size=frame.positions.shape)
            frame.calc = SinglePointCalculator(frame, forces=rng.normal(size=frame.positions.shape))
            frames.append(frame)
        path = cache / name
        write(path, frames, format="xsf")
        paths.append(path)
    return paths


def public_corpus(cache):
    paths, hashes = [], {}
    for url in PUBLIC:
        path = cache / ("public__" + "__".join(url.split("/")[3:5] + [url.rsplit("/", 1)[1]]))
        if not path.exists():
            try:
                with urllib.request.urlopen(url, timeout=60) as response:
                    path.write_bytes(response.read())
            except OSError as error:
                print("skip", url, error, file=sys.stderr)
                continue
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        paths.append(path)
    return paths, hashes


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    from ase.io import read
    import ase

    files = ase_corpus(args.cache)
    public, hashes = public_corpus(args.cache)
    files += public
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), public=len(public), read=0, stable=0, frames=0,
                  ase_frames_equal=0, obabel_read=0, obabel_equal=0)
    failures = []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, row["error"]))
            continue
        counts["read"] += 1
        counts["stable"] += row["stable"]
        ours = row["frames"]
        counts["frames"] += len(ours)
        try:
            theirs = read(path, index=":", format="xsf")
        except Exception as error:  # ASE's own failure
            failures.append((path.name, f"ase: {error}"))
            theirs = []
        for frame, ref in zip(ours, theirs):
            ok = frame["numbers"] == list(map(int, ref.numbers)) and close(
                frame["positions"], ref.positions, 1e-6)
            if ref.pbc.any() and frame["cell"] is not None:
                ok &= close(frame["cell"], ref.cell.array, 1e-6)
            if ref.calc is not None and "forces" in ref.calc.results:
                from ase.units import Hartree
                ok &= frame["forces"] is not None and close(
                    np.asarray(frame["forces"]) * Hartree, ref.get_forces(), 1e-6)
            counts["ase_frames_equal"] += ok
            if not ok:
                failures.append((path.name, "ase frame differs"))
        if len(theirs) != len(ours):
            failures.append((path.name, f"frames {len(ours)} vs ase {len(theirs)}"))
        out = subprocess.run([args.obabel, "-ixsf", str(path), "-oxyz", "-l", "1"],
                             capture_output=True, text=True, check=False).stdout.splitlines()
        if out:
            counts["obabel_read"] += 1
            n = int(out[0])
            atoms = [line.split() for line in out[2:2 + n]]
            from ase.data import atomic_numbers
            numbers = [atomic_numbers[a[0]] for a in atoms]
            xyz = [[float(v) for v in a[1:4]] for a in atoms]
            first = ours[0]
            if numbers == first["numbers"] and close(xyz, first["positions"], 1e-5):
                counts["obabel_equal"] += 1
            else:
                failures.append((path.name, "obabel differs"))
    print(json.dumps({"ase": ase.__version__, **counts, "public_sha256": hashes}, indent=2))
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
