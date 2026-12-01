#!/usr/bin/env python3
"""Check chematic's Alchemy reader and writer against Open Babel.

Corpus: Alchemy files found by GitHub code search
(``ATOMS BONDS CHARGES extension:alc``) and fetched from
raw.githubusercontent.com into --cache (RasMol/RasTop example molecules,
a SiC lattice, Open Babel conversions, a benzene test file); ``validation/alchemy_corpus_2026-12-01.json``
names each file's repository, path and commit (missing files are fetched). Plus ten molecules
embedded with ``obabel --gen3d`` and written by Open Babel as SDF and
Alchemy.

Per file: chematic reads it, writes it (byte-identical where the input
uses Open Babel's columns) and reads its own output back to the same
record. Open Babel 3.1 ``obabel -ialc -osdf`` must give the same elements
(where the type names one and Open Babel gives one: it reads ``CAR`` as
``*``, which is counted), positions (1e-4 A) and bonds with orders
(SINGLE 1, DOUBLE 2, TRIPLE 3; AROMATIC compared as a bond only), and must
read chematic's output the same way.

Usage:
    cargo build --release -p chematic-mol --example alchemy_probe
    python3 scripts/validation/alchemy_files.py --cache /tmp/alc [--obabel PATH]
"""
import argparse
import json
import pathlib
import subprocess
import sys

import numpy as np

PROBE = "target/release/examples/alchemy_probe"
ORDERS = {"SINGLE": 1, "DOUBLE": 2, "TRIPLE": 3, "AROMATIC": None}
SMILES = ["OC(=O)c1ccccc1", "CC(C)(C)OC(=O)N[C@@H](Cc1ccccc1)C(=O)O", "c1ccc2[nH]ccc2c1",
          "ClC(Cl)(Cl)Br", "C1CC2CCC1CC2", "O=S(=O)(N)c1ccc(N)cc1", "C#CC#N",
          "C[Si](C)(C)OC", "OCC(O)CO", "c1ccncc1"]


def sdf_molecule(text):
    lines = text.splitlines()
    natoms, nbonds = int(lines[3][:3]), int(lines[3][3:6])
    atoms = [line.split() for line in lines[4:4 + natoms]]
    bonds = {tuple(sorted((int(line[:3]) - 1, int(line[3:6]) - 1))): int(line[6:9])
             for line in lines[4 + natoms:4 + natoms + nbonds]}
    return [a[3] for a in atoms], [[float(v) for v in a[:3]] for a in atoms], bonds


def same_as_obabel(row, text):
    from rdkit.Chem import GetPeriodicTable

    table = GetPeriodicTable()
    symbols, positions, bonds = sdf_molecule(text)
    numbers = [0 if s == "*" else table.GetAtomicNumber(s) for s in symbols]
    mine = row["atomic_numbers"]
    unknown = sorted({a["atom_type"] for a, n in zip(row["atoms"], numbers) if n == 0})
    ok_elements = all(m is None or n == 0 or m == n for m, n in zip(mine, numbers))
    index = {a["serial"]: k for k, a in enumerate(row["atoms"])}
    ok_bonds = len(bonds) == len(row["bonds"])
    for b in row["bonds"]:
        key = tuple(sorted((index[b["atoms"][0]], index[b["atoms"][1]])))
        want = ORDERS[b["kind"]]
        ok_bonds &= key in bonds and (want is None or bonds[key] == want)
    ok_positions = np.allclose(positions, [a["position"] for a in row["atoms"]], atol=1e-4)
    return ok_elements and ok_bonds and len(numbers) == len(mine) and ok_positions, unknown


def probe(path):
    return json.loads(subprocess.run([PROBE, str(path)], capture_output=True, text=True,
                                     check=True).stdout)


def fetch(cache, listing):
    """Download the listed (repository, path, commit) files missing from cache."""
    import time
    import urllib.parse
    import urllib.request
    cache.mkdir(parents=True, exist_ok=True)
    for repo, path, commit in json.loads(listing.read_text()):
        target = cache / (repo.replace("/", "__") + "__" + path.replace("/", "__"))
        if not target.exists():
            url = f"https://raw.githubusercontent.com/{repo}/{commit}/{urllib.parse.quote(path)}"
            target.write_bytes(urllib.request.urlopen(url, timeout=60).read())
            time.sleep(0.5)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--list", type=pathlib.Path,
                        default=pathlib.Path("validation/alchemy_corpus_2026-12-01.json"))
    args = parser.parse_args()
    fetch(args.cache, args.list)
    work = args.cache / "obabel"
    work.mkdir(exist_ok=True)
    for k, smiles in enumerate(SMILES):
        target = work / f"gen{k}.alc"
        if not target.exists():
            subprocess.run([args.obabel, f"-:{smiles}", "--gen3d", "-oalc", "-O", str(target)],
                           capture_output=True, check=True)
    files = sorted(args.cache.glob("*.alc")) + sorted(work.glob("gen*.alc"))
    counts = dict(files=len(files), read=0, atoms=0, round_trip_equal=0, byte_identical=0,
                  obabel_equal=0, obabel_unknown_element_files=0,
                  obabel_reads_chematic_output=0)
    failures, notes = [], []
    for path in files:
        row = probe(path)
        if "error" in row:
            notes.append((path.name, f"refused: {row['error']}"))
            continue
        counts["read"] += 1
        counts["atoms"] += len(row["atoms"])
        counts["round_trip_equal"] += bool(row.get("round_trip_equal"))
        counts["byte_identical"] += bool(row.get("byte_identical"))
        if not row.get("round_trip_equal"):
            failures.append((path.name, row.get("write_error", "round trip differs")))
            continue
        sdf = subprocess.run([args.obabel, "-ialc", str(path), "-osdf"], capture_output=True,
                             text=True, check=False).stdout
        ok, unknown = same_as_obabel(row, sdf) if sdf else (False, [])
        counts["obabel_equal"] += ok
        if unknown:
            counts["obabel_unknown_element_files"] += 1
            notes.append((path.name, f"Open Babel reads types {unknown} as '*' (no element)"))
        if not ok:
            failures.append((path.name, "Open Babel reads it differently"))
        written = work / "written.alc"
        written.write_text(row["rewritten"])
        again = subprocess.run([args.obabel, "-ialc", str(written), "-osdf"],
                               capture_output=True, text=True, check=False).stdout
        counts["obabel_reads_chematic_output"] += bool(again) and same_as_obabel(row, again)[0]
    print(json.dumps(counts, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
