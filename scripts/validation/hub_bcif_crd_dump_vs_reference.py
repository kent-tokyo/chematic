#!/usr/bin/env python3
"""Compare chematic's BinaryCIF, CHARMM CARD and LAMMPS dump I/O with
biotite, MDAnalysis and ASE.

usage: hub_bcif_crd_dump_vs_reference.py CHEMATIC BCIF_FILE...

Needs `biotite`, `MDAnalysis` and `ase`. Elements and positions are compared
(1e-3 Å); BinaryCIF against biotite's first model, first altloc.
"""

import random
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import ase.io
import MDAnalysis
import numpy as np
from biotite.structure.io import pdbx

warnings.filterwarnings("ignore")


def convert(exe, source, target, path, work, frames=False):
    out = work / "out"
    out.unlink(missing_ok=True)
    command = [exe, "convert", "--input-format", source, "--output-format", target,
               "--input", str(path), "--output", str(out)]
    if frames:
        command.append("--all-frames")
    run = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if run.returncode:
        raise RuntimeError(run.stderr.strip().splitlines()[-1])
    return out.read_text()


def xyz_frames(text):
    lines, frames = text.splitlines(), []
    while lines:
        n = int(lines[0])
        rows = [l.split() for l in lines[2:n + 2]]
        frames.append(([r[0] for r in rows],
                       np.array([[float(v) for v in r[1:4]] for r in rows])))
        lines = lines[n + 2:]
    return frames


def same(got, symbols, positions):
    elements, coords = got
    return (len(elements) == len(symbols)
            and [e.upper() for e in elements] == [s.upper() for s in symbols]
            and np.abs(coords - positions).max() < 1e-3)


def bcif_cases(exe, paths, work, tally):
    for path in paths:
        try:
            array = pdbx.get_structure(pdbx.BinaryCIFFile.read(path), model=1,
                                       altloc="first")
        except Exception:
            continue
        try:
            got = xyz_frames(convert(exe, "bcif", "xyz", path, work))[0]
        except Exception as error:
            tally["bcif"][1].append((path, str(error)))
            continue
        if same(got, list(array.element), array.coord):
            tally["bcif"][0] += 1
        else:
            tally["bcif"][1].append((path, f"{len(got[0])} vs {len(array)} atoms"))


def crd_cases(exe, work, tally):
    rng = random.Random(0)
    for k in range(40):
        n = rng.choice([1, 3, 20, 400])
        names = [rng.choice(["CA", "N", "O", "CB", "HG11", "SD", "CLA", "SOD"])
                 for _ in range(n)]
        positions = np.array([[rng.uniform(-99, 900) for _ in range(3)]
                              for _ in range(n)])
        u = MDAnalysis.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n),
                                      trajectory=True)
        u.add_TopologyAttr("names", names)
        u.add_TopologyAttr("resnames", ["ALA"] * n)
        u.add_TopologyAttr("resids", np.arange(1, n + 1))
        u.add_TopologyAttr("segids", ["PROT"])
        u.atoms.positions = positions
        path = work / f"{k}.crd"
        u.atoms.write(str(path), extended=k % 2 == 0)
        elements = [{"CA": "C", "CB": "C", "HG11": "H", "SD": "S", "CLA": "Cl",
                     "SOD": "Na"}.get(x, x) for x in names]
        stored = MDAnalysis.Universe(str(path)).atoms.positions
        try:
            got = xyz_frames(convert(exe, "crd", "xyz", path, work))[0]
            ok = same(got, elements, stored)
            (work / "back.crd").write_text(convert(exe, "crd", "crd", path, work))
            back = MDAnalysis.Universe(str(work / "back.crd")).atoms
            ok_write = (list(back.names) == names
                        and np.abs(back.positions - stored).max() < 1e-3)
        except Exception as error:
            tally["crd read"][1].append((path, str(error)))
            continue
        for name, good in (("crd read", ok), ("crd write", ok_write)):
            if good:
                tally[name][0] += 1
            else:
                tally[name][1].append((path, ""))


def dump_cases(exe, work, tally):
    rng = random.Random(1)
    for k in range(60):
        n = rng.choice([1, 5, 50])
        triclinic = k % 3 == 0
        scaled = k % 2 == 0
        text = []
        for step in range(rng.choice([1, 3])):
            lx, ly, lz = (rng.uniform(5, 30) for _ in range(3))
            xy, xz, yz = (rng.uniform(-3, 3) if triclinic else 0.0 for _ in range(3))
            lo = [rng.uniform(-5, 5) for _ in range(3)]
            bound_lo = [lo[0] + min(0, xy, xz, xy + xz), lo[1] + min(0, yz), lo[2]]
            bound_hi = [lo[0] + lx + max(0, xy, xz, xy + xz),
                        lo[1] + ly + max(0, yz), lo[2] + lz]
            head = "xy xz yz " if triclinic else ""
            text += ["ITEM: TIMESTEP", str(step * 100), "ITEM: NUMBER OF ATOMS", str(n),
                     f"ITEM: BOX BOUNDS {head}pp pp pp"]
            for a, t in zip(range(3), (xy, xz, yz)):
                text.append(f"{bound_lo[a]:.8f} {bound_hi[a]:.8f}"
                            + (f" {t:.8f}" if triclinic else ""))
            names = ["xs", "ys", "zs"] if scaled else ["x", "y", "z"]
            text.append("ITEM: ATOMS id type element " + " ".join(names))
            ids = list(range(1, n + 1))
            rng.shuffle(ids)
            for i in ids:
                v = [rng.random() for _ in range(3)] if scaled else [
                    rng.uniform(-10, 10) for _ in range(3)]
                text.append(f"{i} 1 {rng.choice(['C', 'O', 'Na', 'H'])} "
                            + " ".join(f"{x:.8f}" for x in v))
        path = work / f"{k}.lammpstrj"
        path.write_text("\n".join(text) + "\n")
        reference = ase.io.read(path, index=":", format="lammps-dump-text")
        try:
            got = xyz_frames(convert(exe, "lammpstrj", "xyz", path, work, frames=True))
            ok = len(got) == len(reference) and all(
                # ASE drops the box origin from scaled coordinates.
                same(g, a.get_chemical_symbols(),
                     a.positions + (a.get_celldisp().ravel() if scaled else 0.0))
                for g, a in zip(got, reference))
        except Exception as error:
            tally["lammpstrj"][1].append((path, str(error)))
            continue
        if ok:
            tally["lammpstrj"][0] += 1
        else:
            tally["lammpstrj"][1].append((path, ""))


def main():
    exe = sys.argv[1]
    work = Path(tempfile.mkdtemp())
    tally = {k: [0, []] for k in ("bcif", "crd read", "crd write", "lammpstrj")}
    bcif_cases(exe, sys.argv[2:], work, tally)
    crd_cases(exe, work, tally)
    dump_cases(exe, work, tally)
    for name, (ok, bad) in tally.items():
        print(f"{name}: {ok}/{ok + len(bad)}")
        for path, why in bad[:6]:
            print(f"    {path}: {why}")


if __name__ == "__main__":
    main()
