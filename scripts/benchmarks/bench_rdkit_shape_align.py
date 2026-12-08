#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible shape alignment with RDKit rdShapeAlign.

Protocol: benchmarks/2026-12-08-rdkit-shape-align/PROTOCOL.md.

Each molecule gets hydrogens (RDKit ``AddHs``) and one ETKDGv3 conformer
(seed 0xF00D). Molecule i is aligned onto molecule i+1 (cyclic). chematic
reads the RDKit MOL block and the same coordinates. A pair matches a setting
only if both refuse it, or both scores and every aligned coordinate are
equal (exact float equality).

Usage:
  bench_rdkit_shape_align.py --sdf FILE --out result.json
  bench_rdkit_shape_align.py --smi FILE --start A --stop B --out result.json
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdShapeAlign

RDLogger.DisableLog("rdApp.*")
SEED = 0xF00D
ALIGN = {
    "colors_opt1": (True, 1.0),
    "no_colors": (False, 1.0),
    "colors_opt0.5": (True, 0.5),
    "colors_opt0": (True, 0.0),
}


def embed(mol):
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    return mol if AllChem.EmbedMolecule(mol, ps) == 0 else None


def load(args):
    raw = []
    if args.sdf:
        raw = list(Chem.SDMolSupplier(args.sdf, removeHs=True))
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
        rmol = Chem.MolFromMolBlock(block, removeHs=False)
        out.append((rmol, chematic.from_mol_block(block), rmol.GetConformer().GetPositions().tolist()))
    return out, skipped


def run(fn):
    try:
        return fn(), None
    except Exception as e:  # noqa: BLE001 - either side may refuse
        return None, type(e).__name__


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf")
    ap.add_argument("--smi")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=10**9)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if bool(args.sdf) == bool(args.smi):
        ap.error("give exactly one of --sdf / --smi")
    mols, skipped = load(args)
    names = list(ALIGN) + ["score_colors", "score_no_colors"]
    stats = {k: {"pairs": 0, "both_refused": 0, "differing": 0} for k in names}
    examples = []
    seconds = {"rdkit": 0.0, "chematic": 0.0}
    opt_c = rdShapeAlign.ShapeInputOptions()
    opt_n = rdShapeAlign.ShapeInputOptions()
    opt_n.useColors = False

    def record(name, i, exp, rerr, got, cerr):
        stats[name]["pairs"] += 1
        if rerr and cerr:
            stats[name]["both_refused"] += 1
        elif rerr or cerr or got != exp:
            stats[name]["differing"] += 1
            if len(examples) < 50:
                examples.append({"pair": i, "setting": name,
                                 "chematic": got[:2] if got else cerr, "rdkit": exp[:2] if exp else rerr})

    for i in range(len(mols)):
        r1, c1, x1 = mols[i]
        r2, c2, x2 = mols[(i + 1) % len(mols)]
        for name, (uc, op) in ALIGN.items():
            probe = Chem.Mol(r2)

            def rd():
                s, c = rdShapeAlign.AlignMol(r1, probe, useColors=uc, opt_param=op)
                return (s, c, probe.GetConformer().GetPositions().tolist())

            t0 = time.perf_counter()
            exp, rerr = run(rd)
            t1 = time.perf_counter()
            got, cerr = run(lambda: tuple(chematic.rdkit_shape_align(c1, x1, c2, x2, use_colors=uc, opt_param=op)))
            t2 = time.perf_counter()
            if got:
                got = (got[0], got[1], [list(p) for p in got[2]])
            seconds["rdkit"] += t1 - t0
            seconds["chematic"] += t2 - t1
            record(name, i, exp, rerr, got, cerr)
        for name, uc, o in (("score_colors", True, opt_c), ("score_no_colors", False, opt_n)):
            exp, rerr = run(lambda: tuple(rdShapeAlign.ScoreMol(r1, r2, o, o)))
            got, cerr = run(lambda: tuple(chematic.rdkit_shape_score(c1, x1, c2, x2, use_colors=uc)))
            record(name, i, exp, rerr, got, cerr)
    result = {
        "protocol": "benchmarks/2026-12-08-rdkit-shape-align/PROTOCOL.md",
        "input": args.sdf or f"{args.smi}[{args.start}:{args.stop}]",
        "rdkit": rdBase.rdkitVersion,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "molecules": len(mols),
        "skipped_not_embedded": skipped,
        "settings": stats,
        "alignment_seconds": {k: round(v, 3) for k, v in seconds.items()},
        "examples": examples,
        "pass": all(s["differing"] == 0 for s in stats.values()),
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print(json.dumps({k: result[k] for k in ("input", "molecules", "skipped_not_embedded", "settings", "alignment_seconds", "pass")}, indent=2))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
