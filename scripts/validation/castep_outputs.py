#!/usr/bin/env python3
"""Check chematic's .castep output reader against ASE and Open Babel.

Corpus: the 12 ``.castep`` files of aiida-castep's test data (GitLab
``bz1/aiida-castep``, commit printed below: geometry optimizations with and
without cell relaxation, MD, spin-polarized, band structure and two
appended runs; CASTEP 17.2-20.11), downloaded into --cache, and the
``test/testdata/castep/md.castep`` (CASTEP 23.1) shipped in the installed
ASE package.

Per file: every frame of the last run is compared with ASE's
``read(format="castep-castep", index=":")`` (which reads only the last
run): element symbols, positions and cell (1e-6 A), the last force block
(1e-9 eV/A), stress (1e-9 GPa), and ASE's ``energy`` and ``free_energy``
must be among the frame's energy lines (1e-9 eV). Open Babel 3.1 ``obabel -icastep`` is compared with the last and the
first frame (interatomic distances, 1e-4 A, because Open Babel rebuilds
the cell from its parameters and so rotates non-orthogonal cells).

Usage:
    cargo build --release -p chematic-mol --example castep_probe
    python3 scripts/validation/castep_outputs.py --cache /tmp/castep [--obabel PATH]
"""
import argparse
import io
import json
import pathlib
import subprocess
import sys
import tarfile
import urllib.request

import numpy as np

PROBE = "target/release/examples/castep_probe"
AIIDA = "523a5b46309eea95191fedb5c37124dd00a6477f"
AIIDA_URL = f"https://gitlab.com/api/v4/projects/bz1%2Faiida-castep/repository/archive.tar.gz?sha={AIIDA}"


def corpus(cache):
    root = cache / "aiida-castep"
    if not root.exists():
        data = urllib.request.urlopen(AIIDA_URL, timeout=300).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as tar:
            tar.extractall(root, filter="data")
    import ase

    md = pathlib.Path(ase.__file__).parent / "test" / "testdata" / "castep" / "md.castep"
    return sorted(root.glob("*/tests/data/**/*.castep")) + [md]


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def compare_ase(path, frames, counts, failures):
    from ase.io import read
    from ase.units import GPa

    images = read(path, format="castep-castep", index=":")
    if len(images) != len(frames):
        failures.append((path.name, f"ase frames {len(images)} vs {len(frames)}"))
        return
    counts["ase_files_equal_frames"] += 1
    for frame, atoms in zip(frames, images):
        counts["ase_frames"] += 1
        same = (frame["atomic_numbers"] == list(map(int, atoms.numbers))
                and close(frame["positions"], atoms.positions, 1e-6)
                and close(frame["cell"], atoms.cell[:], 1e-6))
        counts["ase_geometry_equal"] += same
        results = atoms.calc.results
        checks = []
        if frame["forces"] or "forces" in results:
            checks.append(("forces", bool(frame["forces"]) and "forces" in results
                           and close(frame["forces"][-1]["values"], results["forces"], 1e-9)))
        if frame["stress"] is not None or "stress" in results:
            ok = frame["stress"] is not None and "stress" in results
            if ok:
                s = np.asarray(frame["stress"])
                voigt = [s[0][0], s[1][1], s[2][2], s[1][2], s[0][2], s[0][1]]
                ok = close(voigt, np.asarray(results["stress"]) / GPa, 1e-9)
            checks.append(("stress", ok))
        values = list(frame["energies"].values())
        for key in ("energy", "free_energy"):
            if key in results:
                checks.append((key, any(abs(v - results[key]) < 1e-9 for v in values)))
        for name, ok in checks:
            counts[f"ase_{name}_checked"] += 1
            counts[f"ase_{name}_equal"] += ok
        if not same or not all(ok for _, ok in checks):
            failures.append((path.name, f"ase differs at line {frame['line']}: "
                                        f"{[n for n, ok in checks if not ok] or 'geometry'}"))


def compare_obabel(path, frames, obabel, counts, notes):
    from ase.data import atomic_numbers

    out = subprocess.run([obabel, "-icastep", str(path), "-oxyz"], capture_output=True,
                         text=True, check=False).stdout.splitlines()
    if not out:
        notes.append((path.name, "obabel read nothing"))
        return
    counts["obabel_read"] += 1
    n = int(out[0])
    atoms = [line.split() for line in out[2:2 + n]]

    ob = np.array([[float(v) for v in a[1:4]] for a in atoms])

    def distances(p):
        p = np.asarray(p, float)
        return np.linalg.norm(p[:, None, :] - p[None, :, :], axis=-1)

    # Open Babel rebuilds the cell from a, b, c, alpha, beta, gamma, which
    # rotates non-orthogonal cells, so compare interatomic distances.
    def same(frame):
        return ([atomic_numbers.get(a[0], 0) for a in atoms] == frame["atomic_numbers"]
                and close(distances(ob), distances(frame["positions"]), 1e-4))

    last, first = same(frames[-1]), same(frames[0])
    counts["obabel_equal_last"] += last
    counts["obabel_equal_first"] += first
    moved = not close(frames[0]["positions"], frames[-1]["positions"], 1e-4)
    counts["files_where_atoms_moved"] += moved
    if not last:
        notes.append((path.name, f"obabel returns the {'first' if first else 'an unknown'} frame"
                                  f" ({len(frames)} frames, atoms moved: {moved})"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    import ase

    files = corpus(args.cache)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, runs=0, frames=0, ase_files_equal_frames=0,
                  ase_frames=0, ase_geometry_equal=0, ase_forces_checked=0, ase_forces_equal=0,
                  ase_stress_checked=0, ase_stress_equal=0, ase_energy_checked=0,
                  ase_energy_equal=0, ase_free_energy_checked=0, ase_free_energy_equal=0,
                  obabel_read=0, obabel_equal_last=0, obabel_equal_first=0,
                  files_where_atoms_moved=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, row["error"]))
            continue
        counts["read"] += 1
        counts["runs"] += len(row["runs"])
        counts["frames"] += sum(len(run["frames"]) for run in row["runs"])
        last = row["runs"][-1]["frames"]
        compare_ase(path, last, counts, failures)
        compare_obabel(path, last, args.obabel, counts, notes)
    print(json.dumps({"aiida_castep": AIIDA, "ase": ase.__version__,
                      **counts}, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
