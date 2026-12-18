#!/usr/bin/env python3
"""Screen SDF files for a broad neutral trivalent phosphorus topology.

Uses RDKit for SDF parsing. This is a candidate screen, not a stereochemical
assignment or independent truth data. Explicit P-H bonds are excluded, but
implicit hydrogen, ligand equivalence and geometry are not assessed.
"""
import argparse
import hashlib
import json
from pathlib import Path


def screen(path):
    from rdkit import Chem, RDLogger, __version__ as rdkit_version

    RDLogger.DisableLog("rdApp.*")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    records = unreadable = 0
    hits = []
    for ordinal, mol in enumerate(Chem.SDMolSupplier(str(path), sanitize=False, removeHs=False)):
        records += 1
        if mol is None:
            unreadable += 1
            continue
        for atom in mol.GetAtoms():
            if (atom.GetAtomicNum() == 15 and atom.GetFormalCharge() == 0 and atom.GetDegree() == 3
                    and all(bond.GetBondType() == Chem.BondType.SINGLE for bond in atom.GetBonds())
                    and all(neighbor.GetAtomicNum() != 1 for neighbor in atom.GetNeighbors())):
                hits.append({"record": ordinal, "atom": atom.GetIdx(),
                             "name": mol.GetProp("_Name") if mol.HasProp("_Name") else ""})
    # Detect changes between these reads; callers must keep input files stable
    # because hashing around a separate parser is not an atomic snapshot.
    after = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            after.update(chunk)
    if after.digest() != digest.digest():
        raise ValueError(f"{path}: source changed during screening")
    return {"file": path.name, "sha256": digest.hexdigest(), "rdkit": rdkit_version,
            "records": records, "unreadable": unreadable, "candidates": hits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+")
    args = parser.parse_args()
    for path in args.paths:
        print(json.dumps(screen(path), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
