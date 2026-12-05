#!/usr/bin/env python3
"""Compare XYZ bond inference on development-labelled Platinum records.

Only records marked development in the pinned split are inspected. The mirror
has a different uncompressed SHA-256 from the original split source, so each
selected name and scaffold hash is verified independently. Output for the
local tolerance probe contains third-party structures and must not be committed.
"""
import argparse
import gzip
import hashlib
import json
import math
import platform
import random
import subprocess
import sys
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger, rdBase
from xyz_bond_inference_differential import ALLOWED, compare

MIRROR_SHA256 = "8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--split", required=True, type=Path)
    parser.add_argument("--verification", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--probe-input", required=True, type=Path)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    gz_hash = hashlib.sha256(args.source.read_bytes()).hexdigest()
    if gz_hash != MIRROR_SHA256:
        raise ValueError("unexpected mirror archive SHA-256")
    split_bytes = args.split.read_bytes()
    split = json.loads(split_bytes)
    dev = {r["index"]: r for r in split["rows"] if r.get("split") == "development"}
    if len(dev) != sum(r.get("split") == "development" for r in split["rows"]):
        raise ValueError("duplicate development index")
    verified_bytes = args.verification.read_bytes()
    verified = json.loads(verified_bytes)
    if (
        verified["mirror_archive_sha256"] != gz_hash
        or verified["split_sha256"] != hashlib.sha256(split_bytes).hexdigest()
    ):
        raise ValueError("verification provenance mismatch")
    verified_rows = {r["index"]: r for r in verified["rows"]}
    if len(verified_rows) != len(verified["rows"]) or set(verified_rows) != set(dev):
        raise ValueError("verification does not cover development set")
    for index, expected in dev.items():
        row = verified_rows[index]
        if (
            row["status"] != "ok"
            or row["name"] != expected["name"]
            or row["scaffold_sha256"] != expected["scaffold_sha256"]
        ):
            raise ValueError(f"development verification failed at {index}")
    molecules = {}
    with gzip.open(args.source, "rb") as stream:
        for index, mol in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index in dev:
                molecules[index] = mol
    if set(molecules) != set(dev):
        raise ValueError("development indices not found in source")
    indices = sorted(dev)
    random.Random(71).shuffle(indices)
    result = {
        "platform": platform.platform(),
        "python": sys.version,
        "rdkit": rdBase.rdkitVersion,
        "rdkit_module": rdkit.__file__,
        "chematic": chematic.__version__,
        "chematic_module": chematic.__file__,
        "openbabel": subprocess.check_output([args.obabel, "-V"], text=True).strip(),
        "mirror_archive_sha256": gz_hash,
        "mirror_sdf_sha256": hashlib.sha256(
            gzip.decompress(args.source.read_bytes())
        ).hexdigest(),
        "split_sha256": hashlib.sha256(split_bytes).hexdigest(),
        "split_original_sdf_sha256": split["source_sha256"],
        "verification_sha256": hashlib.sha256(verified_bytes).hexdigest(),
        "verification_rdkit": verified["rdkit"],
        "selection_seed": 71,
        "target": 100,
        "excluded": [],
        "cases": [],
    }
    probe = {"cases": []}
    for index in indices:
        ref, mol = dev[index], molecules[index]
        if mol is None:
            result["excluded"].append({"index": index, "reason": "rdkit_parse"})
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
        if name != ref["name"]:
            raise ValueError(f"split name mismatch at {index}")
        if (
            len(Chem.GetMolFrags(mol)) != 1
            or any(
                a.GetFormalCharge()
                or a.GetNumRadicalElectrons()
                or a.GetAtomicNum() not in ALLOWED
                or a.GetNumImplicitHs() + a.GetNumExplicitHs()
                for a in mol.GetAtoms()
            )
            or mol.GetNumAtoms() > 70
            or not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms())
        ):
            result["excluded"].append(
                {"index": index, "name": name, "reason": "eligibility"}
            )
            continue
        conf = mol.GetConformer()
        positions = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
        if not all(math.isfinite(v) for p in positions for v in (p.x, p.y, p.z)):
            result["excluded"].append(
                {"index": index, "name": name, "reason": "nonfinite"}
            )
            continue
        lines = [str(mol.GetNumAtoms()), f"development {index}"]
        for atom, pos in zip(mol.GetAtoms(), positions, strict=True):
            lines.append(f"{atom.GetSymbol()} {pos.x:.8f} {pos.y:.8f} {pos.z:.8f}")
        xyz = "\n".join(lines) + "\n"
        row = {
            "index": index,
            "name": name,
            "atoms": mol.GetNumAtoms(),
            "xyz_sha256": hashlib.sha256(xyz.encode()).hexdigest(),
            "paths": {},
        }
        for name_path in ("chematic", "openbabel"):
            try:
                if name_path == "chematic":
                    output = chematic.convert(xyz, "xyz", "sdf")
                else:
                    p = subprocess.run(
                        [args.obabel, "-ixyz", "-osdf"],
                        input=xyz,
                        text=True,
                        capture_output=True,
                        check=True,
                    )
                    output = p.stdout
                    if not output.strip():
                        raise ValueError(
                            "Open Babel produced no structure: " + p.stderr.strip()
                        )
                row["paths"][name_path] = compare(mol, output)
            except Exception as exc:
                row["paths"][name_path] = {
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                }
        result["cases"].append(row)
        probe["cases"].append(
            {"index": index, "xyz": xyz, "reference_molblock": Chem.MolToMolBlock(mol)}
        )
        if len(result["cases"]) == result["target"]:
            break
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    args.probe_input.write_text(json.dumps(probe, allow_nan=False))
    for label in ("chematic", "openbabel"):
        rows = [row["paths"][label] for row in result["cases"]]
        print(
            label,
            "cases",
            len(rows),
            "ok",
            sum(r["status"] == "ok" for r in rows),
            "connectivity",
            sum(r.get("connectivity_equal", False) for r in rows),
            "bonds",
            sum(r.get("bond_types_equal", False) for r in rows),
        )


if __name__ == "__main__":
    main()
