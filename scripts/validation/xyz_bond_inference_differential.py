#!/usr/bin/env python3
"""Compare bond inference on identical generated XYZ coordinates.

The source SMILES graph supplies the expected bonds. Coordinates are RDKit
ETKDGv3 geometries, not experimentally measured structures. This benchmark
cannot judge which inferred graph is chemically correct in ambiguous XYZ data.
"""
import argparse
import hashlib
import json
import platform
import random
import subprocess
import sys
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}


def bonds(mol):
    return {
        tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))): str(
            bond.GetBondType()
        )
        for bond in mol.GetBonds()
    }


def compare(reference, output):
    block = output.split("$$$$", 1)[0]
    mol = Chem.MolFromMolBlock(
        block, removeHs=False, sanitize=False, strictParsing=False
    )
    if mol is None:
        raise ValueError("RDKit could not parse output")
    before = [atom.GetAtomicNum() for atom in reference.GetAtoms()]
    after = [atom.GetAtomicNum() for atom in mol.GetAtoms()]
    if before != after:
        return {
            "status": "atom_mismatch",
            "source_atomic_numbers": before,
            "output_atomic_numbers": after,
        }
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        return {"status": "sanitize_error", "error": str(exc)}
    a, b = bonds(reference), bonds(mol)
    missing = [[*edge, a[edge]] for edge in sorted(a.keys() - b.keys())]
    extra = [[*edge, b[edge]] for edge in sorted(b.keys() - a.keys())]
    changed = [
        [*edge, a[edge], b[edge]]
        for edge in sorted(a.keys() & b.keys())
        if a[edge] != b[edge]
    ]
    fields = {
        "formal_charge": lambda atom: atom.GetFormalCharge(),
        "isotope": lambda atom: atom.GetIsotope(),
        "implicit_hydrogens": lambda atom: atom.GetNumImplicitHs()
        + atom.GetNumExplicitHs(),
    }
    changes = {
        name: [
            {"atom": i, "source": fn(left), "output": fn(right)}
            for i, (left, right) in enumerate(
                zip(reference.GetAtoms(), mol.GetAtoms(), strict=True)
            )
            if fn(left) != fn(right)
        ]
        for name, fn in fields.items()
    }
    return {
        "status": "ok",
        "atom_field_changes": changes,
        "missing_bonds": missing,
        "extra_bonds": extra,
        "changed_bond_types": changed,
        "connectivity_equal": not (missing or extra),
        "bond_types_equal": not (missing or extra or changed),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--obabel", default="obabel")
    parser.add_argument("--sample-seed", type=int, default=11)
    parser.add_argument("--exclude-cases", type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    lines = [
        line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()
    ]
    selected = random.Random(args.sample_seed).sample(lines, 500)
    excluded_groups = set()
    excluded_sha256 = None
    if args.exclude_cases:
        raw = args.exclude_cases.read_bytes()
        excluded_sha256 = hashlib.sha256(raw).hexdigest()
        for row in json.loads(raw)["cases"]:
            mol = Chem.MolFromSmiles(row["smiles"])
            if mol is None:
                raise ValueError("could not parse excluded source graph")
            excluded_groups.add(Chem.MolToSmiles(mol, isomericSmiles=False))
    result = {
        "platform": platform.platform(),
        "python": sys.version,
        "rdkit": rdBase.rdkitVersion,
        "rdkit_module": rdkit.__file__,
        "chematic": chematic.__version__,
        "chematic_module": chematic.__file__,
        "openbabel": subprocess.check_output([args.obabel, "-V"], text=True).strip(),
        "corpus_sha256": hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
        "sample_seed": args.sample_seed,
        **(
            {"excluded_cases_sha256": excluded_sha256}
            if excluded_sha256 is not None
            else {}
        ),
        "sample_size": 500,
        "embed_seed": 42,
        "target": 200,
        "excluded": [],
        "cases": [],
    }
    for index, smiles in enumerate(selected):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            result["excluded"].append(
                {"index": index, "smiles": smiles, "reason": "parse_or_fragments"}
            )
            continue
        if Chem.MolToSmiles(mol, isomericSmiles=False) in excluded_groups:
            result["excluded"].append(
                {
                    "index": index,
                    "smiles": smiles,
                    "reason": "overlaps_development_graph",
                }
            )
            continue
        if any(
            a.GetFormalCharge()
            or a.GetNumRadicalElectrons()
            or a.GetAtomicNum() not in ALLOWED
            for a in mol.GetAtoms()
        ):
            result["excluded"].append(
                {
                    "index": index,
                    "smiles": smiles,
                    "reason": "charged_radical_or_element",
                }
            )
            continue
        mol = Chem.AddHs(mol)
        if mol.GetNumAtoms() > 70:
            result["excluded"].append(
                {"index": index, "smiles": smiles, "reason": "over_70_atoms"}
            )
            continue
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            result["excluded"].append(
                {"index": index, "smiles": smiles, "reason": "rdkit_embed"}
            )
            continue
        conf = mol.GetConformer()
        lines_xyz = [str(mol.GetNumAtoms()), f"sample {index}"]
        for atom in mol.GetAtoms():
            p = conf.GetAtomPosition(atom.GetIdx())
            lines_xyz.append(f"{atom.GetSymbol()} {p.x:.8f} {p.y:.8f} {p.z:.8f}")
        xyz = "\n".join(lines_xyz) + "\n"
        row = {
            "index": index,
            "smiles": smiles,
            "atoms": mol.GetNumAtoms(),
            "xyz_sha256": hashlib.sha256(xyz.encode()).hexdigest(),
            "xyz": xyz,
            "paths": {},
        }
        for name in ("chematic", "openbabel"):
            try:
                if name == "chematic":
                    output = chematic.convert(xyz, "xyz", "sdf")
                else:
                    proc = subprocess.run(
                        [args.obabel, "-ixyz", "-osdf"],
                        input=xyz,
                        text=True,
                        capture_output=True,
                        check=True,
                    )
                    output = proc.stdout
                    if not output.strip():
                        raise ValueError(
                            "Open Babel produced no structure: " + proc.stderr.strip()
                        )
                row["paths"][name] = compare(mol, output)
            except Exception as exc:
                row["paths"][name] = {
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                }
        result["cases"].append(row)
        if len(result["cases"]) == result["target"]:
            break
    result["sample_examined"] = index + 1
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    for name in ("chematic", "openbabel"):
        paths = [row["paths"][name] for row in result["cases"]]
        print(
            name,
            "cases",
            len(paths),
            "ok",
            sum(p["status"] == "ok" for p in paths),
            "connectivity",
            sum(p.get("connectivity_equal", False) for p in paths),
            "bond_types",
            sum(p.get("bond_types_equal", False) for p in paths),
        )


if __name__ == "__main__":
    main()
