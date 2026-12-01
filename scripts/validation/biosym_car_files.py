#!/usr/bin/env python3
"""Check chematic's Biosym CAR reader and writer against Open Babel.

Corpus: CAR files found by GitHub code search (``BIOSYM archive
extension:car`` and variants, at most five per repository) and fetched
from raw.githubusercontent.com into --cache under a hash of their
repository and path: Materials Studio exports (periodic cells, surfaces,
slabs, multi-molecule files), 1997 Discover inputs, msi2lmp examples.
``validation/biosym_car_corpus_2026-12-01.json`` names each file's
repository, path and commit (missing files are fetched).

Per file: chematic reads it, writes it (byte-identical where the input
uses the Materials Studio layout) and reads its own output back to the
same record. Open Babel 3.1 reads CAR (it cannot write it) and returns one
molecule per ``end`` block; ``obabel -icar -oxyz`` must give the same
molecules, positions (1e-4 A) and elements where it gives one (it needs
the element column in exact case, so ``AL`` reads as ``*``), the cell of
``obabel -icar -ocif`` must equal the ``PBC`` line, and Open Babel must
read chematic's output the same way. Open Babel runs are cut off after
120 s and counted.

Usage:
    cargo build --release -p chematic-mol --example biosym_car_probe
    python3 scripts/validation/biosym_car_files.py --cache /tmp/car [--obabel PATH]
"""
import argparse
import hashlib
import json
import pathlib
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

PROBE = "target/release/examples/biosym_car_probe"


def cache_name(repo, path):
    return hashlib.sha1(f"{repo}/{path}".encode()).hexdigest()[:16] + ".car"


def fetch(cache, listing):
    """Download the listed (repository, path, commit) files missing from cache."""
    cache.mkdir(parents=True, exist_ok=True)
    entries = json.loads(listing.read_text())
    for repo, path, commit in entries:
        target = cache / cache_name(repo, path)
        if not target.exists():
            url = f"https://raw.githubusercontent.com/{repo}/{commit}/{urllib.parse.quote(path)}"
            target.write_bytes(urllib.request.urlopen(url, timeout=60).read())
            time.sleep(0.5)
    return [cache / cache_name(r, p) for r, p, _ in entries]


def xyz_molecules(text):
    molecules, lines, k = [], text.splitlines(), 0
    while k < len(lines) and lines[k].strip():
        natoms = int(lines[k])
        atoms = [line.split() for line in lines[k + 2:k + 2 + natoms]]
        molecules.append(([a[0] for a in atoms], [[float(v) for v in a[1:4]] for a in atoms]))
        k += 2 + natoms
    return molecules


def obabel(exe, path, fmt):
    """Open Babel's output, or None when it runs past 120 s."""
    try:
        return subprocess.run([exe, "-icar", str(path), f"-o{fmt}"], capture_output=True,
                              text=True, check=False, timeout=120).stdout
    except subprocess.TimeoutExpired:
        return None


def same_as_obabel(row, exe, path):
    from rdkit.Chem import GetPeriodicTable

    table = GetPeriodicTable()
    xyz = obabel(exe, path, "xyz")
    if xyz is None:
        return None, []
    theirs = xyz_molecules(xyz)
    ok = len(theirs) == len(row["molecules"])
    unknown = set()
    for (symbols, positions), atoms, mine in zip(theirs, row["molecules"],
                                                 row["atomic_numbers"]):
        numbers = [0 if s == "*" else table.GetAtomicNumber(s) for s in symbols]
        unknown |= {a["element"] for a, n in zip(atoms, numbers) if n == 0}
        ok &= (len(numbers) == len(atoms)
               and all(n == 0 or m == n for m, n in zip(mine, numbers))
               and np.allclose(positions, [a["position"] for a in atoms], atol=1e-4))
    if row["cell"]:
        cif = obabel(exe, path, "cif")
        values = [float(re.search(rf"_cell_{k}\s+(\S+)", cif).group(1)) for k in (
            "length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
        ok &= np.allclose(values, row["cell"]["lengths"] + row["cell"]["angles"], atol=1e-4)
    return ok, sorted(unknown)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--list", type=pathlib.Path,
                        default=pathlib.Path("validation/biosym_car_corpus_2026-12-01.json"))
    args = parser.parse_args()
    files = fetch(args.cache, args.list)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, periodic=0, molecules=0, atoms=0,
                  round_trip_equal=0, byte_identical=0, obabel_equal=0,
                  obabel_unknown_element_files=0, obabel_timeout=0,
                  obabel_reads_chematic_output=0)
    failures, notes = [], []
    written = args.cache / "written" / "written.car"
    written.parent.mkdir(exist_ok=True)
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, f"refused: {row['error']}"))
            continue
        counts["read"] += 1
        counts["periodic"] += row["cell"] is not None
        counts["molecules"] += len(row["molecules"])
        counts["atoms"] += sum(map(len, row["molecules"]))
        counts["round_trip_equal"] += bool(row.get("round_trip_equal"))
        counts["byte_identical"] += bool(row.get("byte_identical"))
        if not row.get("round_trip_equal"):
            failures.append((path.name, row.get("write_error", "round trip differs")))
            continue
        ok, unknown = same_as_obabel(row, args.obabel, path)
        if ok is None:
            counts["obabel_timeout"] += 1
            notes.append((path.name, "Open Babel did not finish in 120 s"))
            continue
        counts["obabel_equal"] += ok
        if unknown:
            counts["obabel_unknown_element_files"] += 1
            notes.append((path.name, f"Open Babel reads elements {unknown} as '*'"))
        if not ok:
            failures.append((path.name, "Open Babel reads it differently"))
        written.write_text(row["rewritten"])
        counts["obabel_reads_chematic_output"] += bool(
            same_as_obabel(row, args.obabel, written)[0])
    print(json.dumps(counts, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
