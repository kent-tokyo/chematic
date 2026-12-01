#!/usr/bin/env python3
"""Check chematic's CSSR reader and writer on real files against chemfiles and Open Babel.

Corpus: CSSR files found by GitHub code search (``SPGR extension:cssr``,
first 300 hits, at most six per repository) and fetched from
raw.githubusercontent.com into --cache: RASPA, Zeo++/pyzeo, pymatgen,
chemfiles, MOF and zeolite data sets, Open Babel conversions and a fuzzing
corpus. ``validation/cssr_corpus_2026-12-01.json`` names each file's repository, path and
commit; missing files are fetched.

Per file: chematic reads it, writes it, and reads its own output back to
the same record. Where chemfiles 0.10 reads the file, its cell, atom names,
positions (1e-4 A) and bonds equal chematic's. Open Babel 3.1 writes CSSR
but cannot read it: ten molecules are embedded with ``--gen3d``, written as
SDF and converted to CSSR by Open Babel, and chematic's reading of the CSSR
must equal the SDF (positions 1e-4 A, bonds as neighbor pairs).

Usage:
    cargo build --release -p chematic-mol --example cssr_probe
    python3 scripts/validation/cssr_files.py --cache /tmp/cssr [--obabel PATH]
"""
import argparse
import json
import pathlib
import subprocess
import sys

import numpy as np

PROBE = "target/release/examples/cssr_probe"


def close(a, b, tol):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))


def chemfiles_check(path, row, counts, notes):
    import chemfiles

    chemfiles.set_warnings_callback(lambda message: None)
    try:
        frame = chemfiles.Trajectory(str(path), "r", "CSSR").read()
    except chemfiles.ChemfilesError as exc:  # fixed CCDC columns only; not an Exception
        notes.append((path.name, f"chemfiles: {str(exc)[:60]}"))
        return
    counts["chemfiles_read"] += 1
    names = [atom.name for atom in frame.atoms]
    bonds = sorted(tuple(sorted(map(int, b))) for b in frame.topology.bonds)
    index = {a["serial"]: k for k, a in enumerate(row["atoms"])}
    mine = sorted({tuple(sorted((k, index[n]))) for k, a in enumerate(row["atoms"])
                   for n in a["neighbors"]})
    checks = {
        "cell": close(list(frame.cell.lengths) + list(frame.cell.angles),
                      row["cell_lengths"] + row["cell_angles"], 1e-3),
        "names": names == [a["label"] for a in row["atoms"]],
        "positions": close(frame.positions, row["cartesian_positions"], 1e-4),
        "bonds": bonds == mine,
    }
    for key, ok in checks.items():
        counts[f"chemfiles_{key}_equal"] += ok
    bad = [k for k, ok in checks.items() if not ok]
    if bad:
        notes.append((path.name, f"chemfiles differs: {bad}"))


SMILES = ["OC(=O)c1ccccc1", "CC(C)(C)OC(=O)N[C@@H](Cc1ccccc1)C(=O)O", "c1ccc2[nH]ccc2c1",
          "ClC(Cl)(Cl)Br", "C1CC2CCC1CC2", "O=S(=O)(N)c1ccc(N)cc1", "C#CC#N", "[NH3+]CC(=O)[O-]",
          "OCC(O)CO", "c1ccncc1"]


def obabel_written(obabel, workdir, counts, failures):
    """Open Babel writes CSSR only: read what it writes from 3D SDF records."""
    for k, smiles in enumerate(SMILES):
        sdf = workdir / f"ob{k}.sdf"
        subprocess.run([obabel, f"-:{smiles}", "--gen3d", "-osdf", "-O", str(sdf)],
                       capture_output=True, check=True)
        cssr = workdir / f"ob{k}.cssr"
        subprocess.run([obabel, str(sdf), "-ocssr", "-O", str(cssr)], capture_output=True,
                       check=True)
        lines = sdf.read_text().splitlines()
        natoms, nbonds = int(lines[3][:3]), int(lines[3][3:6])
        positions = [[float(v) for v in line.split()[:3]] for line in lines[4:4 + natoms]]
        bonds = sorted(tuple(sorted((int(line[:3]) - 1, int(line[3:6]) - 1)))
                       for line in lines[4 + natoms:4 + natoms + nbonds])
        row = json.loads(subprocess.run([PROBE, str(cssr)], capture_output=True, text=True,
                                        check=True).stdout)
        counts["obabel_written"] += 1
        if "error" in row:
            failures.append((smiles, row["error"]))
            continue
        index = {a["serial"]: i for i, a in enumerate(row["atoms"])}
        mine = sorted({tuple(sorted((i, index[n]))) for i, a in enumerate(row["atoms"])
                       for n in a["neighbors"]})
        ok = close(positions, row["cartesian_positions"], 1e-4) and mine == bonds and bool(
            row.get("round_trip_equal"))
        counts["obabel_written_equal"] += ok
        if not ok:
            failures.append((smiles, "differs from the SDF Open Babel wrote it from"))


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
                        default=pathlib.Path("validation/cssr_corpus_2026-12-01.json"))
    args = parser.parse_args()
    fetch(args.cache, args.list)
    files = sorted(args.cache.glob("*.cssr"))
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, atoms=0, written=0, round_trip_equal=0,
                  chemfiles_read=0, chemfiles_cell_equal=0, chemfiles_names_equal=0,
                  chemfiles_positions_equal=0, chemfiles_bonds_equal=0,
                  obabel_written=0, obabel_written_equal=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            notes.append((path.name, f"refused: {row['error']}"))
            continue
        counts["read"] += 1
        counts["atoms"] += len(row["atoms"])
        counts["written"] += "rewritten" in row
        counts["round_trip_equal"] += bool(row.get("round_trip_equal"))
        if not row.get("round_trip_equal"):
            failures.append((path.name, row.get("write_error", "round trip differs")))
        chemfiles_check(path, row, counts, notes)
    workdir = args.cache / "obabel"
    workdir.mkdir(exist_ok=True)
    obabel_written(args.obabel, workdir, counts, failures)
    print(json.dumps(counts, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
