#!/usr/bin/env python3
"""Check chematic's Chem3D Cartesian reader and writer against Open Babel.

Corpus: Chem3D Cartesian files found by GitHub code search
(``extension:c3d1``, ``c3d2``, ``cc1``, ``cc2``; kept when the content is a
Chem3D table) and fetched from raw.githubusercontent.com into --cache:
Open Babel conversions, Materials Project cells and fullerenes written by
other programs (tab separated, CRLF, trailing 0 neighbors);
``validation/chem3d_corpus_2026-12-01.json`` names each file's
repository, path and commit (missing files are fetched). Plus ten
molecules embedded with ``obabel --gen3d`` and written by Open Babel as
both ``c3d1`` and ``c3d2``.

Per file: chematic reads it, writes it (byte-identical where the input
uses Open Babel's columns) and reads its own output back to the same
record. Open Babel 3.1 ``obabel -ic3d1 -osdf`` must give the same
positions (1e-4 A), bonds (as atom pairs; the format has no orders) and
elements where it gives one (it takes the whole symbol column, so a
label such as ``C1`` reads as ``*``), and must read chematic's output the
same way. Open Babel runs are cut off after 60 s (it does not finish
the larger fullerenes) and counted.

Usage:
    cargo build --release -p chematic-mol --example chem3d_probe
    python3 scripts/validation/chem3d_files.py --cache /tmp/c3d [--obabel PATH]
"""
import argparse
import json
import pathlib
import subprocess
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

PROBE = "target/release/examples/chem3d_probe"
SMILES = ["OC(=O)c1ccccc1", "CC(C)(C)OC(=O)N[C@@H](Cc1ccccc1)C(=O)O", "c1ccc2[nH]ccc2c1",
          "ClC(Cl)(Cl)Br", "C1CC2CCC1CC2", "O=S(=O)(N)c1ccc(N)cc1", "C#CC#N",
          "C[Si](C)(C)OC", "OCC(O)CO", "CC#N.[Na+].[Cl-]"]


def fetch(cache, listing):
    """Download the listed (repository, path, commit) files missing from cache."""
    cache.mkdir(parents=True, exist_ok=True)
    for repo, path, commit in json.loads(listing.read_text()):
        target = cache / (repo.replace("/", "__") + "__" + path.replace("/", "__"))
        if not target.exists():
            url = f"https://raw.githubusercontent.com/{repo}/{commit}/{urllib.parse.quote(path)}"
            target.write_bytes(urllib.request.urlopen(url, timeout=60).read())
            time.sleep(0.5)
    return [cache / (r.replace("/", "__") + "__" + p.replace("/", "__"))
            for r, p, _ in json.loads(listing.read_text())]


def sdf_molecule(text):
    lines = text.splitlines()
    natoms, nbonds = int(lines[3][:3]), int(lines[3][3:6])
    atoms = [line.split() for line in lines[4:4 + natoms]]
    bonds = {tuple(sorted((int(line[:3]) - 1, int(line[3:6]) - 1)))
             for line in lines[4 + natoms:4 + natoms + nbonds]}
    return [a[3] for a in atoms], [[float(v) for v in a[:3]] for a in atoms], bonds


def same_as_obabel(row, text):
    from rdkit.Chem import GetPeriodicTable

    table = GetPeriodicTable()
    symbols, positions, bonds = sdf_molecule(text)
    numbers = [0 if s == "*" else table.GetAtomicNumber(s) for s in symbols]
    mine = row["atomic_numbers"]
    unknown = sorted({a["symbol"] for a, n in zip(row["atoms"], numbers) if n == 0})
    ok = (len(numbers) == len(mine)
          and all(n == 0 or m == n for m, n in zip(mine, numbers))
          and bonds == {tuple(b) for b in row["bonds"]}
          and np.allclose(positions, [a["position"] for a in row["atoms"]], atol=1e-4))
    return ok, unknown


def probe(path):
    return json.loads(subprocess.run([PROBE, str(path)], capture_output=True, text=True,
                                     check=True).stdout)


def obabel_sdf(obabel, path):
    """Open Babel's SDF of a file, or None when it runs past 60 s."""
    try:
        return subprocess.run([obabel, "-ic3d1", str(path), "-osdf"], capture_output=True,
                              text=True, check=False, timeout=60).stdout
    except subprocess.TimeoutExpired:
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--list", type=pathlib.Path,
                        default=pathlib.Path("validation/chem3d_corpus_2026-12-01.json"))
    args = parser.parse_args()
    files = fetch(args.cache, args.list)
    work = args.cache / "obabel"
    work.mkdir(exist_ok=True)
    for k, smiles in enumerate(SMILES):
        for fmt in ("c3d1", "c3d2"):
            target = work / f"gen{k}.{fmt}"
            if not target.exists():
                subprocess.run([args.obabel, f"-:{smiles}", "--gen3d", f"-o{fmt}", "-O",
                                str(target)], capture_output=True, check=True)
            files.append(target)
    counts = dict(files=len(files), read=0, atoms=0, round_trip_equal=0, byte_identical=0,
                  obabel_equal=0, obabel_timeout=0, obabel_unlabelled_files=0,
                  obabel_reads_chematic_output=0)
    failures, notes = [], []
    for path in files:
        row = probe(path)
        if "error" in row:
            failures.append((path.name, f"refused: {row['error']}"))
            continue
        counts["read"] += 1
        counts["atoms"] += len(row["atoms"])
        counts["round_trip_equal"] += bool(row.get("round_trip_equal"))
        counts["byte_identical"] += bool(row.get("byte_identical"))
        if not row.get("round_trip_equal"):
            failures.append((path.name, row.get("write_error", "round trip differs")))
            continue
        sdf = obabel_sdf(args.obabel, path)
        if sdf is None:
            counts["obabel_timeout"] += 1
            notes.append((path.name, "Open Babel did not finish in 60 s"))
            continue
        ok, unknown = same_as_obabel(row, sdf) if sdf else (False, [])
        counts["obabel_equal"] += ok
        if unknown:
            counts["obabel_unlabelled_files"] += 1
            notes.append((path.name, f"Open Babel reads symbols {unknown} as '*'"))
        if not ok:
            failures.append((path.name, "Open Babel reads it differently"))
        written = work / "written.c3d1"
        written.write_text(row["rewritten"])
        again = obabel_sdf(args.obabel, written)
        counts["obabel_reads_chematic_output"] += bool(again) and same_as_obabel(row, again)[0]
    print(json.dumps(counts, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
