#!/usr/bin/env python3
"""Check chematic's PubChem compound JSON reader against PubChem and Open Babel.

Corpus: PubChem compound JSON files found by GitHub code search
(``PC_Compounds extension:json``, at most six per repository) and fetched
from raw.githubusercontent.com into --cache under a hash of their
repository and path; files that are not PubChem compound records are
left out. ``validation/pubchem_json_corpus_2026-12-01.json`` names each
file's repository, path and commit (missing files are fetched). Files use
both enum spellings (numbers, or names such as ``"c"`` and ``"single"``).

Per compound: chematic's molecule, written as SMILES, must have the same
RDKit canonical non-isomeric SMILES (all hydrogens explicit) as PubChem's own
connectivity SMILES in the record's ``props`` (``SMILES``/``Connectivity``
or ``SMILES``/``Canonical``) where the record has one; PubChem's SMILES
leaves out complex and ionic bonds, so the comparison uses the molecule
without them (``smiles_without_zero_order`` of the probe). Open Babel 3.1
``obabel -ipcjson -osdf`` must give, in files where it returns every
compound, the same elements, formal charges,
bonds with orders (complex and ionic as order 0) and first-conformer positions (1e-4 A).

Usage:
    cargo build --release -p chematic-mol --example pubchem_json_probe
    python3 scripts/validation/pubchem_json_files.py --cache /tmp/pcjson [--obabel PATH]
"""
import argparse
import hashlib
import json
import pathlib
import subprocess
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

PROBE = "target/release/examples/pubchem_json_probe"
SDF_CHARGE_VALUE = {3: 1, 2: 2, 1: 3, 0: 0, 5: -1, 6: -2, 7: -3}
OB_ORDER = {1: 1, 2: 2, 3: 3, 4: 4, 6: 0, 7: 0}


def cache_name(repo, path):
    return hashlib.sha1(f"{repo}/{path}".encode()).hexdigest()[:16] + ".json"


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


def pubchem_smiles(compound):
    for prop in compound.get("props", []):
        urn = prop.get("urn", {})
        if urn.get("label") == "SMILES" and urn.get("name") in ("Connectivity", "Canonical"):
            return prop["value"]["sval"]
    return None


def canonical(smiles):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol)
        mol = Chem.AddHs(mol)
    except Exception:  # noqa: BLE001 - RDKit raises several exception types
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def sdf_molecules(text):
    """Molecules of Open Babel's SDF, with ``M  CHG``/``ZCH`` charges and
    ``M  ZBO`` zero bond orders applied."""
    out = []
    for block in text.split("$$$$\n"):
        lines = block.splitlines()
        if len(lines) < 4:
            continue
        natoms, nbonds = int(lines[3][:3]), int(lines[3][3:6])
        atoms = lines[4:4 + natoms]
        bond_lines = lines[4 + natoms:4 + natoms + nbonds]
        charges = [SDF_CHARGE_VALUE.get(int(a[36:39]), 0) for a in atoms]
        orders = [int(b[6:9]) for b in bond_lines]
        for line in lines[4 + natoms + nbonds:]:
            fields = line.split()
            if line.startswith(("M  CHG", "M  ZCH")):
                for k in range(3, len(fields), 2):
                    charges[int(fields[k]) - 1] = int(fields[k + 1])
            elif line.startswith("M  ZBO"):
                for k in range(3, len(fields), 2):
                    orders[int(fields[k]) - 1] = int(fields[k + 1])
        out.append({
            "symbols": [a[31:34].strip() for a in atoms],
            "positions": [[float(a[0:10]), float(a[10:20]), float(a[20:30])] for a in atoms],
            "charges": charges,
            "bonds": {tuple(sorted((int(b[:3]) - 1, int(b[3:6]) - 1))): order
                      for b, order in zip(bond_lines, orders)},
        })
    return out


def same_as_obabel(mine, theirs):
    from rdkit.Chem import GetPeriodicTable

    table = GetPeriodicTable()
    atoms = mine["atoms"]
    if len(theirs["symbols"]) != len(atoms):
        return False
    numbers = [table.GetAtomicNumber(s) if s not in ("*", "R", "R#") else None
               for s in theirs["symbols"]]
    index = {a["aid"]: k for k, a in enumerate(atoms)}
    bonds = {tuple(sorted((index[b["aid1"]], index[b["aid2"]]))): b["order"] for b in mine["bonds"]}
    ok = all(n is None or a["atomic_number"] == n for a, n in zip(atoms, numbers))
    ok &= [a["charge"] for a in atoms] == theirs["charges"]
    ok &= set(bonds) == set(theirs["bonds"])
    ok &= all(OB_ORDER[bonds[k]] == v for k, v in theirs["bonds"].items() if bonds[k] in OB_ORDER)
    if mine["conformers"]:
        ok &= np.allclose(theirs["positions"], mine["conformers"][0]["positions"], atol=1e-4)
    return bool(ok)


def check_file(path, row, args, counts, failures, notes):
    source = json.loads(path.read_text())
    records = source["PC_Compounds"] if "PC_Compounds" in source else [source]
    sdf = subprocess.run([args.obabel, "-ipcjson", str(path), "-osdf"], capture_output=True,
                         text=True, check=False).stdout
    theirs = sdf_molecules(sdf)
    if len(theirs) != len(row["compounds"]):
        counts["obabel_skipped_files"] += 1
        notes.append((path.name, f"Open Babel returns {len(theirs)} of {len(row['compounds'])}"
                                 " compounds; not compared"))
        theirs = []
    for k, (mine, record) in enumerate(zip(row["compounds"], records)):
        counts["compounds"] += 1
        counts["atoms"] += len(mine["atoms"])
        counts["conformers"] += len(mine["conformers"])
        if not mine["atoms"]:
            counts["compounds_without_atoms"] += 1
            continue
        if "molecule_error" in mine:
            notes.append((f"{path.name}#{k}", mine["molecule_error"]))
            continue
        want = pubchem_smiles(record)
        if want is not None:
            counts["pubchem_smiles"] += 1
            got = canonical(mine["smiles_without_zero_order"])
            if got is not None and got == canonical(want):
                counts["pubchem_smiles_equal"] += 1
            else:
                failures.append((f"{path.name}#{k}", f"SMILES {mine['smiles']} vs PubChem {want}"))
        if k < len(theirs):
            counts["obabel_compared"] += 1
            if same_as_obabel(mine, theirs[k]):
                counts["obabel_equal"] += 1
            else:
                failures.append((f"{path.name}#{k}", "Open Babel reads it differently"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--list", type=pathlib.Path,
                        default=pathlib.Path("validation/pubchem_json_corpus_2026-12-01.json"))
    args = parser.parse_args()
    files = fetch(args.cache, args.list)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, compounds=0, compounds_without_atoms=0, atoms=0,
                  conformers=0, obabel_skipped_files=0,
                  pubchem_smiles=0, pubchem_smiles_equal=0, obabel_compared=0, obabel_equal=0)
    failures, notes = [], []
    for path, row in zip(files, rows, strict=True):
        if "error" in row:
            failures.append((path.name, f"refused: {row['error']}"))
            continue
        counts["read"] += 1
        check_file(path, row, args, counts, failures, notes)
    print(json.dumps(counts, indent=2))
    for note in notes:
        print("NOTE", note, file=sys.stderr)
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
