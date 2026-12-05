#!/usr/bin/env python3
"""Compare RDKit and chematic MMFF94 from the same RDKit-generated coordinates.

Each chematic arm is loaded in a separate Python process. Supply site-package
paths for the RDKit reference and each wheel; NumPy must be importable by the
selected interpreter. The comparison does not establish independent 3D quality.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import random
import subprocess
import sys
import tempfile
from pathlib import Path

CORPUS = Path(__file__).resolve().parents[2] / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
ARM = r'''
import json, math, sys
sys.path.insert(0, sys.argv[1])
import chematic
reference = json.load(open(sys.argv[2]))
rows = []
for r in reference:
    item = {"index": r["index"], "smiles": r["smiles"]}
    try:
        mol = chematic.from_smiles(r["smiles"]).add_hydrogens()
        initial = mol.rdkit_mmff_energy(r["coords"])
        status, energy, coords = mol.rdkit_mmff_optimize(r["coords"], max_iters=200)
        flat = [v for xyz in coords for v in xyz]
        if len(flat) != len(r["optimized"]) or not all(math.isfinite(v) for v in flat + [initial, energy]):
            raise ValueError("invalid coordinates or nonfinite energy")
        item.update(initial_delta=initial-r["initial"], status=status,
                    energy_delta=energy-r["energy"],
                    max_coordinate_delta_A=max(abs(a-b) for a,b in zip(flat,r["optimized"])))
    except Exception as exc:
        item["error"] = f"{type(exc).__name__}: {exc}"
    rows.append(item)
print(json.dumps({"version": chematic.__version__, "module_path": chematic.__file__, "rows": rows}, allow_nan=False))
'''


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rdkit", required=True, help="RDKit site-packages path")
    ap.add_argument("--arm", action="append", required=True, help="name=chematic site-packages path")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    sys.path.insert(0, args.rdkit)
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    smiles = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    rows, excluded = [], []
    for index, smi in enumerate(random.Random(7).sample(smiles, args.sample)):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            excluded.append({"index": index, "smiles": smi, "reason": "parse_or_fragments"})
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) < 0:
            excluded.append({"index": index, "smiles": smi, "reason": "embed_failed"})
            continue
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
        if props is None:
            excluded.append({"index": index, "smiles": smi, "reason": "no_mmff_parameters"})
            continue
        coords = mol.GetConformer().GetPositions().tolist()
        field = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100, ignoreInterfragInteractions=True)
        field.Initialize()
        initial = field.CalcEnergy()
        status = field.Minimize(maxIts=200, forceTol=1e-4)
        rows.append({"index": index, "smiles": smi, "coords": coords, "initial": initial,
                     "status": status, "energy": field.CalcEnergy(), "optimized": list(field.Positions())})
    result = {"rdkit": rdBase.rdkitVersion, "rdkit_path": rdBase.__file__, "python": sys.version,
              "platform": platform.platform(), "machine": platform.machine(),
              "corpus_sha256": hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              "sample": args.sample, "sample_seed": 7, "embedding_seed": 42,
              "excluded": excluded, "reference": [{k: v for k, v in row.items() if k not in ("coords", "optimized")} for row in rows],
              "arms": {}}
    with tempfile.TemporaryDirectory() as tmp:
        ref_path = Path(tmp) / "reference.json"
        ref_path.write_text(json.dumps(rows, allow_nan=False))
        for spec in args.arm:
            name, path = spec.split("=", 1)
            if not name or not path or name in result["arms"]:
                ap.error("each arm must have a unique nonempty name and path")
            proc = subprocess.run([sys.executable, "-c", ARM, path, str(ref_path)], capture_output=True, text=True, check=True)
            arm = json.loads(proc.stdout.strip().splitlines()[-1])
            result["arms"][name] = arm
            matched = sum("error" not in row and row["status"] == ref["status"] for row, ref in zip(arm["rows"], rows))
            print(f"{name}: {matched}/{len(rows)} status matches", flush=True)
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
