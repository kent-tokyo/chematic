#!/usr/bin/env python3
"""Compare the hub's VASP, FHI-aims and CP2K output readers with ASE/dpdata.

Usage:

    python hub_dft_outputs_vs_ase.py CHEMATIC DPDATA_TESTS

`DPDATA_TESTS` is the `tests` directory of a dpdata checkout (LGPL; the files
are not part of this repository). Also writes XDATCAR files with ASE.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write


def ours(chematic, path, source):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out.xyz"
        r = subprocess.run(
            [chematic, "convert", "--input-format", source, "--output-format",
             "extxyz", "--all-frames", "--input", str(path), "--output", str(out)],
            capture_output=True, text=True,
        )
        if r.returncode:
            raise RuntimeError(r.stderr.strip())
        return read(out, index=":", format="extxyz")


def energy(atoms):
    return None if atoms.calc is None else atoms.calc.results.get("energy")


def compare(theirs, mine):
    if len(theirs) != len(mine):
        return f"{len(mine)} frames, reference has {len(theirs)}"
    for k, (a, b) in enumerate(zip(theirs, mine)):
        if a.get_chemical_symbols() != b.get_chemical_symbols():
            return f"frame {k}: elements differ"
        if not np.allclose(a.positions, b.positions, atol=1e-5):
            return f"frame {k}: positions differ by {abs(a.positions - b.positions).max()}"
        if a.cell.rank == 3 and not np.allclose(a.cell.array, b.cell.array, atol=1e-5):
            return f"frame {k}: cell differs"
        if energy(a) is not None and (
            energy(b) is None or abs(energy(a) - energy(b)) > 1e-5
        ):
            return f"frame {k}: energy {energy(b)} != {energy(a)}"
    return None


def cases(tests):
    poscars = tests / "poscars"
    for path in sorted(poscars.glob("*")):
        name = path.name.lower()
        if "outcar" in name and path.suffix != ".py":
            yield path, "outcar", "vasp-out"
        elif name.startswith("vasprun"):
            yield path, "vasprun", "vasp-xml"
    for path in sorted((tests / "fhi_aims").glob("out*")):
        yield path, "aimsout", "aims-output"
    for path in sorted((tests / "cp2k").glob("*/*")):
        if path.name in ("cp2k_output", "cp2k_2025_output", "cp2k.log"):
            yield path, "cp2kout", "cp2k/output"


def dpdata_frames(path):
    import dpdata

    data = dpdata.LabeledSystem(str(path), fmt="cp2k/output").data
    names = [data["atom_names"][t] for t in data["atom_types"]]
    return [
        Atoms(names, positions=p, cell=c, pbc=True)
        for p, c in zip(data["coords"], data["cells"])
    ], list(data["energies"])


def main():
    chematic, tests = sys.argv[1], Path(sys.argv[2])
    agree, failures, skipped = 0, [], []
    for path, source, reference in cases(tests):
        label = f"{path.parent.name}/{path.name}"
        try:
            if source == "cp2kout":
                theirs, energies = dpdata_frames(path)
            else:
                theirs = read(path, index=":", format=reference)
        except Exception as error:  # noqa: BLE001 - reference cannot read it
            skipped.append((label, str(error)[:80]))
            continue
        try:
            mine = ours(chematic, path, source)
        except Exception as error:  # noqa: BLE001
            failures.append((label, str(error)[:200]))
            continue
        why = compare(theirs, mine)
        if source == "cp2kout" and why is None:
            for a, e in zip(mine, energies):
                if abs(energy(a) - e) > 1e-4:
                    why = f"energy {energy(a)} != {e}"
        if why:
            failures.append((label, why))
        else:
            agree += 1

    rng = np.random.default_rng(11)
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(30):
            n = int(rng.integers(1, 20))
            cell = np.eye(3) * rng.uniform(4, 15, 3) + rng.uniform(-2, 2, (3, 3))
            symbols = sorted(rng.choice(["H", "O", "Si", "Fe"], n).tolist())
            frames = [
                Atoms(symbols, positions=rng.uniform(0, 8, (n, 3)), cell=cell, pbc=True)
                for _ in range(int(rng.integers(1, 5)))
            ]
            path = Path(tmp) / f"XDATCAR{i}"
            write(path, frames, format="vasp-xdatcar")
            why = compare(read(path, index=":", format="vasp-xdatcar"),
                          ours(chematic, path, "xdatcar"))
            if why:
                failures.append((path.name, why))
            else:
                agree += 1
    print(f"{agree}/{agree + len(failures)} agree, {len(skipped)} unreadable by the reference")
    for item in failures:
        print("FAIL", item)
    for item in skipped:
        print("skip", item)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
