#!/usr/bin/env python3
"""Check chematic's pw.x output reader against ASE and Open Babel.

Corpus: every ``test-suite/pw_*/benchmark.out*`` of Quantum ESPRESSO
(GitLab QEF/q-e, ``develop`` at the commit printed below), downloaded as
one archive into --cache.

Per file: chematic reads every configuration. The configurations that have
configurations are compared with ASE's
``read(format="espresso-out", index=":", results_required=False)`` (ASE's
2006 units, as its reader uses): element symbols, positions and cell
(1e-6 A), total energy (1e-8 Ry), forces (1e-8 Ry/bohr) and stress
(1e-8 Ry/bohr^3). The last
configuration is compared with Open Babel 3.1 ``obabel -ipwscf`` (1e-4 A).

Usage:
    cargo build --release -p chematic-mol --example pwscf_probe
    python3 scripts/validation/pwscf_outputs.py --cache /tmp/qe [--obabel PATH]
"""
import argparse
import hashlib
import io
import json
import pathlib
import subprocess
import sys
import tarfile
import urllib.request

import numpy as np

PROBE = "target/release/examples/pwscf_probe"
COMMIT = "15288d079e9cddf9028477aa0fe16068824296c9"
ARCHIVE = ("https://gitlab.com/api/v4/projects/QEF%2Fq-e/repository/archive.tar.gz"
           f"?sha={COMMIT}&path=test-suite")


def corpus(cache):
    root = cache / f"q-e-{COMMIT}-test-suite"
    if not root.exists():
        data = urllib.request.urlopen(ARCHIVE, timeout=300).read()
        print("archive sha256", hashlib.sha256(data).hexdigest(), file=sys.stderr)
        with tarfile.open(fileobj=io.BytesIO(data)) as tar:
            tar.extractall(cache, filter="data")
        found = [p for p in cache.iterdir() if p.name.endswith("-test-suite")]
        found[0].rename(root)
    return sorted(root.glob("test-suite/pw_*/benchmark.out*"))


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def has_results(frame):
    return frame["energy_ry"] is not None or frame["forces"] or frame["stress"]


def compare_ase(path, frames, counts, failures, notes):
    from ase.io import read
    from ase.units import create_units

    units = create_units("2006")
    ry, bohr = units["Ry"], units["Bohr"]
    try:
        images = read(path, format="espresso-out", index=":", results_required=False)
    except Exception as exc:  # noqa: BLE001 - ASE raises many types
        counts["ase_errors"] += 1
        notes.append((path, f"ase error: {type(exc).__name__}: {exc}"))
        return
    if len(frames) != len(images):
        failures.append((path, f"ase frames {len(images)} vs {len(frames)}"))
        return
    counts["ase_files_equal_frames"] += 1
    # Hybrid-functional (EXX) runs print several total energies for one
    # configuration; ASE reports the first, chematic the last (converged).
    printed = sum(1 for line in path.read_text(errors="replace").splitlines()
                  if line.startswith("!") and "total energy" in line)
    several = printed > sum(1 for f in frames if f["energy_ry"] is not None)
    for frame, atoms in zip(frames, images):
        counts["ase_frames"] += 1
        same = (frame["atomic_numbers"] == list(map(int, atoms.numbers))
                and close(frame["positions"], atoms.positions, 1e-6)
                and close(frame["cell"], atoms.cell[:], 1e-6))
        counts["ase_geometry_equal"] += same
        if not same:
            failures.append((path, f"ase geometry differs at line {frame['line']}"))
        results = atoms.calc.results if atoms.calc is not None else {}
        checks = []
        if frame["forces"] is not None or "forces" in results:
            ase_forces = results.get("forces")
            checks.append(("forces", ase_forces is not None and frame["forces"] is not None
                           and close(frame["forces"], ase_forces * bohr / ry, 1e-8)))
        if frame["stress"] is not None or "stress" in results:
            full = results.get("stress")
            ok = full is not None and frame["stress"] is not None
            if ok:
                voigt = [[0, 5, 4], [5, 1, 3], [4, 3, 2]]
                ase = [[-full[voigt[i][j]] * bohr**3 / ry for j in range(3)] for i in range(3)]
                ok = close(frame["stress"], ase, 1e-8)
            checks.append(("stress", ok))
        if frame["energy_ry"] is not None or "energy" in results:
            energy = results.get("energy")
            checks.append(("energy", energy is not None and frame["energy_ry"] is not None
                           and abs(frame["energy_ry"] - energy / ry) < 1e-8))
        for name, ok in checks:
            counts[f"ase_{name}_checked"] += 1
            counts[f"ase_{name}_equal"] += ok
            if ok:
                continue
            if name == "energy" and several:
                counts["ase_energy_first_of_several"] += 1
                notes.append((path, f"ase reports the first of several energies (line {frame['line']})"))
            else:
                failures.append((path, f"ase {name} differs at line {frame['line']}"))


def compare_obabel(path, frames, obabel, counts, notes):
    out = subprocess.run([obabel, "-ipwscf", str(path), "-oxyz"], capture_output=True,
                         text=True, check=False).stdout.splitlines()
    if not out:
        notes.append((path, "obabel read nothing"))
        return
    counts["obabel_read"] += 1
    from ase.data import atomic_numbers
    n = int(out[0])
    atoms = [line.split() for line in out[2:2 + n]]
    last = frames[-1]
    same = ([atomic_numbers.get(a[0], 0) for a in atoms] == last["atomic_numbers"]
            and close([[float(v) for v in a[1:4]] for a in atoms], last["positions"], 1e-4))
    counts["obabel_equal"] += same
    if not same:
        notes.append((path, f"obabel last frame differs ({n} atoms, chematic "
                            f"{len(last['atomic_numbers'])})"))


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
    counts = dict(files=len(files), read=0, runs=0, frames=0, frames_with_results=0,
                  ase_errors=0, ase_files_equal_frames=0, ase_frames=0, ase_geometry_equal=0,
                  ase_forces_checked=0, ase_forces_equal=0, ase_stress_checked=0,
                  ase_stress_equal=0, ase_energy_checked=0, ase_energy_equal=0, ase_energy_first_of_several=0,
                  obabel_read=0, obabel_equal=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        name = f"{path.parent.name}/{path.name}"
        path = pathlib.Path(path)
        if "error" in row:
            failures.append((name, row["error"]))
            continue
        counts["read"] += 1
        frames = [f for run in row["runs"] for f in run["frames"]]
        counts["runs"] += len(row["runs"])
        counts["frames"] += len(frames)
        counts["frames_with_results"] += sum(
            1 for f in frames if f["energy_ry"] is not None or f["forces"] or f["stress"])
        compare_ase(path, frames, counts, failures, notes)
        compare_obabel(path, frames, args.obabel, counts, notes)
    print(json.dumps({"commit": COMMIT, "ase": ase.__version__, **counts}, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
