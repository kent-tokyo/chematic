#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible torsion fingerprint deviation with RDKit.

Protocol: benchmarks/2026-12-08-rdkit-tfd/PROTOCOL.md.

Each molecule gets hydrogens (RDKit ``AddHs``) and five ETKDGv3 conformers
(seed 0xF00D). chematic reads the RDKit MOL block of the molecule and the
same conformer coordinates. ``TorsionFingerprints.GetTFDMatrix`` and
``Mol.rdkit_tfd_matrix`` are compared under four settings; a molecule
matches a setting only if both refuse it, or every matrix entry is equal
(``--tolerance 0``, the default) or within ``--tolerance`` (absolute). With
a tolerance, the bit-identical count and the largest absolute difference
are reported as well, so a cross-platform run records both.

Usage:
  bench_rdkit_tfd.py --sdf FILE --out result.json
  bench_rdkit_tfd.py --smi FILE --start A --stop B --out result.json
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import TorsionFingerprints as TF

RDLogger.DisableLog("rdApp.*")
SEED = 0xF00D
N_CONFS = 5
SETTINGS = {
    "default": ({}, {}),
    "no_weights": ({"useWeights": False}, {"use_weights": False}),
    "max_dev_spec": ({"maxDev": "spec"}, {"max_dev": "spec"}),
    "colinear_bonds": ({"ignoreColinearBonds": False}, {"ignore_colinear_bonds": False}),
}


def embed(mol):
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    cids = list(AllChem.EmbedMultipleConfs(mol, N_CONFS, ps))
    return mol if len(cids) >= 2 else None


def load(args):
    raw = []
    if args.sdf:
        for mol in Chem.SDMolSupplier(args.sdf, removeHs=True):
            raw.append(mol)
    else:
        with open(args.smi, encoding="utf-8") as fh:
            for i, line in enumerate(fh):
                if i < args.start:
                    continue
                if i >= args.stop:
                    break
                smi = line.split()[0] if line.strip() else ""
                raw.append(Chem.MolFromSmiles(smi) if smi else None)
    out, skipped = [], 0
    for mol in raw:
        mol = embed(mol) if mol is not None and mol.GetNumAtoms() > 0 else None
        if mol is None:
            skipped += 1
            continue
        block = Chem.MolToMolBlock(mol, forceV3000=mol.GetNumAtoms() > 999)
        confs = [c.GetPositions().tolist() for c in mol.GetConformers()]
        out.append((mol, chematic.from_mol_block(block), confs))
    return out, skipped


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf")
    ap.add_argument("--smi")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=10**9)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tolerance", type=float, default=0.0,
                    help="absolute tolerance per matrix entry (default 0 = bit-identical)")
    args = ap.parse_args()
    if bool(args.sdf) == bool(args.smi):
        ap.error("give exactly one of --sdf / --smi")
    mols, skipped = load(args)
    stats = {k: {"molecules": 0, "both_refused": 0, "bit_identical": 0, "within_tolerance": 0,
                 "differing": 0, "max_abs_diff": 0.0} for k in SETTINGS}
    examples = []
    seconds = {"rdkit": 0.0, "chematic": 0.0}
    for i, (rmol, cmol, confs) in enumerate(mols):
        for name, (rd_kw, ch_kw) in SETTINGS.items():
            t0 = time.perf_counter()
            try:
                exp, rerr = list(TF.GetTFDMatrix(rmol, **rd_kw)), None
            except Exception as e:  # RDKit raises IndexError/ZeroDivisionError
                exp, rerr = None, type(e).__name__
            t1 = time.perf_counter()
            try:
                got, cerr = cmol.rdkit_tfd_matrix(confs, **ch_kw), None
            except ValueError as e:
                got, cerr = None, str(e)
            t2 = time.perf_counter()
            seconds["rdkit"] += t1 - t0
            seconds["chematic"] += t2 - t1
            stats[name]["molecules"] += 1
            st = stats[name]
            if rerr and cerr:
                st["both_refused"] += 1
                continue
            if not (rerr or cerr) and len(got) == len(exp):
                if got == exp:
                    st["bit_identical"] += 1
                    continue
                dev = max(abs(a - b) for a, b in zip(got, exp))
                st["max_abs_diff"] = max(st["max_abs_diff"], dev)
                if dev <= args.tolerance:
                    st["within_tolerance"] += 1
                    continue
            st["differing"] += 1
            if len(examples) < 50:
                examples.append({"molecule": i, "smiles": Chem.MolToSmiles(Chem.RemoveHs(rmol)),
                                 "setting": name, "chematic": got or cerr, "rdkit": exp or rerr})
    result = {
        "protocol": "benchmarks/2026-12-08-rdkit-tfd/PROTOCOL.md",
        "input": args.sdf or f"{args.smi}[{args.start}:{args.stop}]",
        "rdkit": rdBase.rdkitVersion,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "molecules": len(mols),
        "skipped_not_embedded": skipped,
        "tolerance": args.tolerance,
        "settings": stats,
        "seconds": {k: round(v, 3) for k, v in seconds.items()},
        "examples": examples,
        "pass": all(s["differing"] == 0 for s in stats.values()),
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print(json.dumps({k: result[k] for k in ("input", "molecules", "skipped_not_embedded", "tolerance", "settings", "seconds", "pass")}, indent=2))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
