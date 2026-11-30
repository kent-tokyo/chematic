#!/usr/bin/env python3
"""Check chematic's SHELX .ins/.res reader against ASE and Open Babel.

Corpus (written to --cache, not committed): crystals written by ASE's
``res`` writer, and the same crystals rewritten in SHELXL style (ZERR, SYMM,
UNIT, FVAR with free-variable occupancies, U(ij) split over ``=``
continuation lines, ``AFIX``/``PART``, ``!`` comments, ``HKLF``/``END`` and
trailing Q peaks).

Per file: chematic reads it and writes it back byte for byte; atomic
numbers and Cartesian positions agree with ASE's ``read(format="res")``
(1e-6 A, AIRSS-style files only) and with Open Babel 3.1 ``obabel -ires``
(1e-4 A, Open Babel prints 5 decimals), with and without the dummy `*`
atoms Open Babel adds.

Usage:
    cargo build --release -p chematic-mol --example shelx_probe
    python3 scripts/validation/shelx_files.py --cache /tmp/shelx [--obabel PATH]
"""
import argparse
import json
import pathlib
import subprocess
import sys

import numpy as np

PROBE = "target/release/examples/shelx_probe"


def structures():
    from ase.build import bulk
    from ase.spacegroup import crystal

    return {
        "nacl": bulk("NaCl", "rocksalt", a=5.64),
        "si": bulk("Si", "diamond", a=5.43, cubic=True),
        "cu": bulk("Cu", "fcc", a=3.6),
        "mgo": bulk("MgO", "rocksalt", a=4.21, cubic=True),
        "zno": bulk("ZnO", "wurtzite", a=3.25, c=5.2),
        "rutile": crystal(["Ti", "O"], basis=[(0, 0, 0), (0.3, 0.3, 0.0)],
                          spacegroup=136, cellpar=[4.6, 4.6, 2.95, 90, 90, 90]),
        "monoclinic": crystal(["C", "O", "N", "H"],
                              basis=[(0.1, 0.2, 0.3), (0.25, 0.1, 0.4), (0.4, 0.3, 0.1),
                                     (0.05, 0.45, 0.2)],
                              spacegroup=14, cellpar=[7.12, 9.87, 12.34, 90, 101.2, 90]),
    }


def shelxl_style(atoms, title):
    """An .res a refinement program could have written for `atoms`."""
    cell = atoms.cell.cellpar()
    symbols = sorted(set(atoms.get_chemical_symbols()))
    frac = atoms.get_scaled_positions(wrap=False)
    lines = [f"TITL {title} in P1",
             "CELL 0.71073 " + " ".join(f"{v:.4f}" for v in cell),
             "ZERR 1 0.0010 0.0010 0.0010 0.010 0.010 0.010",
             "LATT -1", "SFAC " + " ".join(symbols),
             "UNIT " + " ".join(str(atoms.get_chemical_symbols().count(s)) for s in symbols),
             "L.S. 4", "FVAR 1.00000 0.70000"]
    for i, (symbol, f) in enumerate(zip(atoms.get_chemical_symbols(), frac)):
        sfac = symbols.index(symbol) + 1
        name = f"{symbol}{i + 1}"[:4]
        occ = "21.00000" if i % 3 == 1 else "11.00000"
        if i % 2 == 0:
            lines.append(f"{name:<5} {sfac} {f[0]:.6f} {f[1]:.6f} {f[2]:.6f} {occ} 0.01000 0.01100 =")
            lines.append("    0.01200 0.00000 0.00010 0.00000")
        else:
            lines.append(f"{name:<5} {sfac} {f[0]:.6f} {f[1]:.6f} {f[2]:.6f} {occ} 0.02000 ! iso")
    lines[8:8] = ["PART 0", "AFIX 0"]
    lines += ["HKLF 4", "END", "Q1 1 0.1 0.2 0.3 11.0 0.05 1.10"]
    return "\n".join(lines) + "\n"


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    import ase
    from ase.data import atomic_numbers
    from ase.io import read, write

    files, ase_files = [], set()
    for name, atoms in structures().items():
        path = args.cache / f"{name}_ase.res"
        write(path, atoms, format="res")
        files.append(path)
        ase_files.add(path)
        path = args.cache / f"{name}_shelxl.res"
        path.write_text(shelxl_style(atoms, name))
        files.append(path)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, identical=0, ase_checked=0, ase_equal=0,
                  obabel_read=0, obabel_equal=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, row["error"]))
            continue
        counts["read"] += 1
        counts["identical"] += row["identical"]
        if path in ase_files:
            counts["ase_checked"] += 1
            ref = read(path, format="res")
            if row["numbers"] == list(map(int, ref.numbers)) and close(
                    row["positions"], ref.positions, 1e-6):
                counts["ase_equal"] += 1
            else:
                failures.append((path.name, "ase differs"))
        out = subprocess.run([args.obabel, "-ires", str(path), "-oxyz"], capture_output=True,
                             text=True, check=False).stdout.splitlines()
        if out:
            counts["obabel_read"] += 1
            n = int(out[0])
            atoms = [line.split() for line in out[2:2 + n]]
            dummies = [a for a in atoms if a[0] == "*"]
            real = [a for a in atoms if a[0] != "*"]
            counts["obabel_dummy_atoms"] = counts.get("obabel_dummy_atoms", 0) + len(dummies)
            same = [atomic_numbers.get(a[0], 0) for a in real] == row["numbers"] and close(
                [[float(v) for v in a[1:4]] for a in real], row["positions"], 1e-4)
            counts["obabel_equal_without_dummies"] = (
                counts.get("obabel_equal_without_dummies", 0) + same)
            if same and not dummies:
                counts["obabel_equal"] += 1
            else:
                notes.append((path.name, f"obabel: {len(real)} of {len(row['numbers'])} atoms"
                              f" {'match' if same else 'differ'}, {len(dummies)} '*' atoms"))
        else:
            notes.append((path.name, "obabel read nothing"))
    print(json.dumps({"ase": ase.__version__, **counts}, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
