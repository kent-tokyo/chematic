#!/usr/bin/env python3
"""Check specified stereo through XYZ-to-SDF using RDKit's 3D stereo oracle."""
import argparse
import hashlib
import json
import platform
import sys
import subprocess
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdCIPLabeler
from xyz_bond_inference_differential import compare


def labels(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        if atom.HasProp("_CIPCode"):
            atom.ClearProp("_CIPCode")
    for bond in copy.GetBonds():
        if bond.HasProp("_CIPCode"):
            bond.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(copy)
    result = {}
    for atom in copy.GetAtoms():
        if atom.HasProp("_CIPCode"):
            result[f"a:{atom.GetIdx()}"] = atom.GetProp("_CIPCode")
    for bond in copy.GetBonds():
        if bond.HasProp("_CIPCode"):
            i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            result[f"b:{i}:{j}"] = bond.GetProp("_CIPCode")
    return result


def compare_labels(expected, actual):
    return {
        "specified": len(expected),
        "matched": sum(actual.get(key) == value for key, value in expected.items()),
        "inverted": sorted(
            key
            for key, value in expected.items()
            if key in actual and actual[key] != value
        ),
        "unassigned": sorted(key for key in expected if key not in actual),
    }


def labels_from_xyz(mol, xyz):
    lines = xyz.splitlines()
    if int(lines[0]) != mol.GetNumAtoms() or len(lines) != mol.GetNumAtoms() + 2:
        raise ValueError("XYZ atom count mismatch")
    copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    conf = Chem.Conformer(copy.GetNumAtoms())
    conf.Set3D(True)
    for i, (atom, line) in enumerate(zip(copy.GetAtoms(), lines[2:], strict=True)):
        element, x, y, z = line.split()
        if element != atom.GetSymbol():
            raise ValueError("XYZ atom order mismatch")
        conf.SetAtomPosition(i, (float(x), float(y), float(z)))
    copy.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)
    return labels(copy)


def score_case(row, obabel):
    ref = Chem.MolFromSmiles(row["smiles"])
    if ref is None:
        raise ValueError("reference parse failed")
    ref = Chem.AddHs(ref)
    expected = labels(ref)
    source = compare_labels(expected, labels_from_xyz(ref, row["xyz"]))
    result = {
        "index": row["index"],
        "specified": expected,
        "source_geometry": source,
        "paths": {},
    }
    for name in ("chematic", "openbabel"):
        try:
            if name == "chematic":
                output = chematic.convert(row["xyz"], "xyz", "sdf")
            else:
                proc = subprocess.run(
                    [obabel, "-ixyz", "-osdf"],
                    input=row["xyz"],
                    text=True,
                    capture_output=True,
                    check=True,
                )
                output = proc.stdout
                if not output.strip():
                    raise ValueError("Open Babel produced no output")
            graph = compare(ref, output)
            if graph["status"] != "ok" or not graph["bond_types_equal"]:
                result["paths"][name] = {"status": "graph_mismatch", "graph": graph}
                continue
            out = Chem.MolFromMolBlock(
                output.split("$$$$", 1)[0],
                removeHs=False,
                sanitize=True,
                strictParsing=False,
            )
            if out is None:
                raise ValueError("RDKit failed to read output")
            result["paths"][name] = {
                "status": "ok",
                "rdkit_readback": compare_labels(expected, labels(out)),
            }
        except Exception as exc:
            result["paths"][name] = {
                "status": "error",
                "error": f"{type(exc).__name__}: {exc}",
            }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, nargs="+")
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    out = {
        "rdkit": rdBase.rdkitVersion,
        "rdkit_module": rdBase.__file__,
        "chematic": chematic.__version__,
        "chematic_module": chematic.__file__,
        "openbabel": subprocess.check_output([args.obabel, "-V"], text=True).strip(),
        "python": sys.version,
        "platform": platform.platform(),
        "datasets": [],
    }
    for path in args.cases:
        raw = path.read_bytes()
        case_data = json.loads(raw)
        rows = []
        for row in case_data["cases"]:
            try:
                rows.append(score_case(row, args.obabel))
            except Exception as exc:
                rows.append(
                    {
                        "index": row["index"],
                        "status": "reference_error",
                        "error": f"{type(exc).__name__}: {exc}",
                    }
                )
        out["datasets"].append(
            {"input_sha256": hashlib.sha256(raw).hexdigest(), "cases": rows}
        )
        print(
            path,
            "cases",
            len(rows),
            "reference errors",
            sum(r.get("status") == "reference_error" for r in rows),
        )
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
