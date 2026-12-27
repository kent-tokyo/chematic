#!/usr/bin/env python3
"""Compare hub input/output formats against ASE on random periodic structures.

For each format ASE writes a structure that chematic reads (converted to
extended XYZ), and chematic writes one that ASE reads. Elements, positions
and cell must agree. Usage:

    python hub_new_formats_vs_reference.py [path/to/chematic]
"""

import io
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write

CHEMATIC = sys.argv[1] if len(sys.argv) > 1 else "target/release/chematic"
# chematic ID -> ASE format name.
FORMATS = {
    "extxyz": "extxyz",
    "gen": "gen",
    "cell": "castep-cell",
    "pwi": "espresso-in",
    "cp2k": None,  # ASE has no CP2K input reader
    "fdf": None,  # ASE has no fdf writer or reader
}


def structures(n=40):
    rng = np.random.default_rng(7)
    symbols = ["H", "C", "N", "O", "Na", "Cl", "Fe", "Si", "Br", "U"]
    for i in range(n):
        count = int(rng.integers(1, 30))
        cell = np.eye(3) * rng.uniform(4, 15, 3) + rng.uniform(-2, 2, (3, 3))
        atoms = Atoms(
            [symbols[k] for k in rng.integers(0, len(symbols), count)],
            positions=rng.uniform(0, 8, (count, 3)),
            cell=cell,
            pbc=True,
        )
        yield i, atoms


def convert(text, source, target):
    tmp = Path(tempfile.mkdtemp())
    inp, out = tmp / "in", tmp / "out"
    inp.write_text(text)
    r = subprocess.run(
        [CHEMATIC, "convert", "--input-format", source, "--output-format", target,
         "--input", str(inp), "--output", str(out)],
        capture_output=True, text=True,
    )
    if r.returncode:
        raise RuntimeError(r.stderr.strip())
    return out.read_text()


def same(a, b, cell_rotation_free):
    """Elements, then positions and cell; CASTEP and others may reorder atoms."""
    if sorted(a.get_chemical_symbols()) != sorted(b.get_chemical_symbols()):
        return "elements differ"
    if cell_rotation_free:
        if not np.allclose(a.cell.cellpar(), b.cell.cellpar(), atol=1e-4):
            return "cell parameters differ"
        pa = a.get_scaled_positions(wrap=False)
        pb = b.get_scaled_positions(wrap=False)
    else:
        if not np.allclose(a.cell.array, b.cell.array, atol=1e-4):
            return "cell differs"
        pa, pb = a.positions, b.positions
    left = list(range(len(b)))
    for s, p in zip(a.get_chemical_symbols(), pa):
        hit = next((j for j in left
                    if b[j].symbol == s and np.allclose(p, pb[j], atol=1e-4)), None)
        if hit is None:
            return "positions differ"
        left.remove(hit)
    return None


def main():
    failures = []
    total = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, atoms in structures():
            source = io.StringIO()
            write(source, atoms, format="extxyz")
            source = source.getvalue()
            for ours, theirs in FORMATS.items():
                if theirs is None:
                    # Round trip through chematic alone.
                    total += 1
                    back = convert(convert(source, "extxyz", ours), ours, "extxyz")
                    why = same(atoms, read(io.StringIO(back), format="extxyz"), False)
                    if why:
                        failures.append((i, ours, "round trip", why))
                    continue
                path = Path(tmp) / f"{i}.{ours}"
                total += 2
                try:
                    if ours == "cell":
                        write(path, atoms, format=theirs)
                    elif ours == "pwi":
                        kinds = {s: f"{s}.UPF" for s in set(atoms.get_chemical_symbols())}
                        write(path, atoms, format=theirs, pseudopotentials=kinds)
                    else:
                        write(path, atoms, format=theirs)
                    back = convert(path.read_text(), ours, "extxyz")
                    why = same(atoms, read(io.StringIO(back), format="extxyz"),
                               ours == "cell")
                    if why:
                        failures.append((i, ours, "read", why))
                    path.write_text(convert(source, "extxyz", ours))
                    why = same(atoms, read(path, format=theirs), ours == "cell")
                    if why:
                        failures.append((i, ours, "write", why))
                except Exception as error:  # noqa: BLE001 - report, do not stop
                    failures.append((i, ours, "error", str(error)[:200]))
    print(f"{total - len(failures)}/{total} agree")
    for failure in failures[:20]:
        print(failure)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
