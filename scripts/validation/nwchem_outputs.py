#!/usr/bin/env python3
"""Check chematic's NWChem log reader against cclib and Open Babel.

Corpus: every ``data/NWChem/**/*.out`` of cclib's test data at the commit
below (NWChem 6.0 to 7.0.2: HF/DFT single points and optimizations,
BOMD, MP2, CCSD(T), TD-DFT, IR, polarizability, a cation doublet), listed
with GitHub code search and fetched from raw.githubusercontent.com into
--cache.

Per file: atomic numbers (every frame), charge and multiplicity equal
cclib's; cclib's ``atomcoords`` equal chematic's frames, 1e-6 A; cclib's
``scfenergies`` equal chematic's SCF/DFT energies (1e-8 Hartree), minus the
line-search points cclib skips. Open Babel 3.1 ``obabel -inwo`` is
compared with chematic's frames (1e-4 A).

Usage:
    cargo build --release -p chematic-mol --example nwchem_probe
    python3 scripts/validation/nwchem_outputs.py --cache /tmp/nwchem [--obabel PATH]
"""
import argparse
import json
import pathlib
import subprocess
import sys
import time
import urllib.request

import numpy as np

CCLIB_COMMIT = "1ed6fb7b7d0b95f2767c12071e22841e18bb845e"
PROBE = "target/release/examples/nwchem_probe"


def corpus(cache):
    listing = cache / "list.json"
    if not listing.exists():
        paths = set()
        for page in (1, 2):
            url = ("https://api.github.com/search/code?q=repo:cclib/cclib+path:data/NWChem"
                   f"&per_page=100&page={page}")
            with urllib.request.urlopen(url, timeout=60) as response:
                paths |= {i["path"] for i in json.load(response)["items"]}
            time.sleep(3)
        listing.write_text(json.dumps(sorted(p for p in paths if p.endswith(".out"))))
    files = []
    for path in json.loads(listing.read_text()):
        local = cache / path.replace("/", "__")
        if not local.exists():
            url = f"https://raw.githubusercontent.com/cclib/cclib/{CCLIB_COMMIT}/{path}"
            with urllib.request.urlopen(url, timeout=60) as response:
                local.write_bytes(response.read())
        files.append(local)
    return files


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def subsequence(values, ref):
    """``ref`` matched in order inside ``values`` (1e-8), or None."""
    out, k = [], 0
    for value in values:
        if k < len(ref) and abs(value - ref[k]) <= 1e-8:
            out.append(value)
            k += 1
    return out if k == len(ref) else None


def compare_obabel(path, row, obabel, counts, notes):
    from cclib.parser.utils import PeriodicTable

    out = subprocess.run([obabel, "-inwo", str(path), "-oxyz"], capture_output=True,
                         text=True, check=False).stdout.splitlines()
    if not out:
        notes.append((path.name, "obabel read nothing"))
        return
    counts["obabel_read"] += 1
    n = int(out[0])
    atoms = [line.split() for line in out[2:2 + n]]
    table = PeriodicTable()
    numbers = [table.number.get(a[0], 0) for a in atoms]
    try:
        positions = [[float(v) for v in a[1:4]] for a in atoms]
    except ValueError:
        notes.append((path.name, "obabel printed unparsable coordinates"))
        return
    last = row["frames"][-1]
    same_last = numbers == last["atomic_numbers"] and close(positions, last["positions"], 1e-4)
    counts["obabel_equal_last"] += same_last
    if not same_last:
        match = [k for k, f in enumerate(row["frames"])
                 if numbers == f["atomic_numbers"] and close(positions, f["positions"], 1e-4)]
        notes.append((path.name, f"obabel differs from the last frame; equals frames {match}"
                                 f" of {len(row['frames'])}"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    import cclib
    from cclib.parser.utils import convertor

    files = corpus(args.cache)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, frames=0, cclib_read=0, atoms_equal=0,
                  charge_mult_equal=0, coords_equal=0, coord_sets=0, energies_equal=0,
                  energies=0, gradients_equal=0, gradients=0, obabel_read=0, obabel_equal_last=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, row["error"]))
            continue
        counts["read"] += 1
        counts["frames"] += len(row["frames"])
        data = cclib.io.ccread(str(path))
        if data is None:
            notes.append((path.name, "cclib read nothing"))
        else:
            counts["cclib_read"] += 1
            ok_atoms = all(f["atomic_numbers"] == list(map(int, data.atomnos))
                           for f in row["frames"])
            ok_cm = (row["charge"], row["multiplicity"]) == (
                getattr(data, "charge", None), getattr(data, "mult", None))
            mine = [f["positions"] for f in row["frames"]]
            if "QMD Run Information" in path.read_text(errors="replace"):
                # cclib's BOMD trajectory: the gradient tables.
                mine = [g["positions"] for g in row["gradients"]]
            ok_coords = close(mine, data.atomcoords, 1e-6)
            scf = [e["hartree"] for e in row["energies"] if e["method"] in ("SCF", "DFT")]
            ref = [convertor(e, "eV", "hartree") for e in getattr(data, "scfenergies", [])]
            energies = subsequence(scf, ref)
            ok_energies = energies is not None and len(scf) >= len(ref)
            energies = energies or []
            grads = [g["gradient"] for g in row["gradients"]]
            ok_grads = close(grads, getattr(data, "grads", []), 1e-9) if grads else (
                not hasattr(data, "grads"))
            counts["gradients_equal"] += ok_grads
            counts["gradients"] += len(grads)
            counts["atoms_equal"] += ok_atoms
            counts["charge_mult_equal"] += ok_cm
            counts["coords_equal"] += ok_coords
            counts["coord_sets"] += len(mine)
            counts["energies_equal"] += ok_energies
            counts["energies"] += len(energies)
            bad = [n for n, ok in (("atoms", ok_atoms), ("charge/mult", ok_cm),
                                   ("coords", ok_coords), ("energies", ok_energies),
                                   ("gradients", ok_grads)) if not ok]
            if bad:
                failures.append((path.name, f"cclib differs: {bad}"))
        compare_obabel(path, row, args.obabel, counts, notes)
    print(json.dumps({"cclib": cclib.__version__, "cclib_commit": CCLIB_COMMIT, **counts},
                     indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
