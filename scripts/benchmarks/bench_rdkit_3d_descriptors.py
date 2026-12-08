#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible 3D descriptor vectors with RDKit.

Families: CalcAUTOCORR3D, CalcRDF, CalcMORSE, CalcWHIM, CalcGETAWAY and
CalcCoulombMat (protocol: benchmarks/2026-12-08-rdkit-3d-descriptors/PROTOCOL.md).

Each molecule is written to a MOL block by RDKit, read back by both RDKit
and chematic, and both libraries compute the descriptors on those same
4-decimal coordinates. A value matches when it is equal (NaN equals NaN);
Coulomb-matrix entries match within a relative 1e-9.

Usage:
  bench_rdkit_3d_descriptors.py --sdf FILE [--limit N] --out result.json
  bench_rdkit_3d_descriptors.py --smi FILE --start A --stop B --out result.json
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolDescriptors as rd

RDLogger.DisableLog("rdApp.*")
SEED = 0xF00D
FAMILIES = ("autocorr3d", "rdf", "morse", "whim", "getaway", "coulomb")


def source_mols(args):
    if args.sdf:
        supplier = Chem.SDMolSupplier(args.sdf, removeHs=False)
        for i, mol in enumerate(supplier):
            if args.limit is not None and i >= args.limit:
                break
            yield f"{args.sdf}#{i}", mol
        return
    with open(args.smi, encoding="utf-8") as fh:
        for i, line in enumerate(fh):
            if i < args.start:
                continue
            if i >= args.stop:
                break
            smi = line.split()[0] if line.strip() else ""
            mol = Chem.MolFromSmiles(smi) if smi else None
            if mol is not None:
                mol = Chem.AddHs(mol)
                if AllChem.EmbedMolecule(mol, randomSeed=SEED) != 0:
                    mol = None
            yield f"{args.smi}#{i}", mol


def coords_from_block(block: str) -> list[list[float]]:
    lines = block.splitlines()
    if "V3000" in lines[3]:
        out, inside = [], False
        for line in lines:
            if "BEGIN ATOM" in line:
                inside = True
                continue
            if "END ATOM" in line:
                break
            if inside:
                t = line.split()
                out.append([float(t[4]), float(t[5]), float(t[6])])
        return out
    n = int(lines[3][0:3])
    return [
        [float(l[0:10]), float(l[10:20]), float(l[20:30])] for l in lines[4 : 4 + n]
    ]


def same(a: float, b: float, rel: float | None) -> bool:
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if rel is None:
        return a == b
    return abs(a - b) <= rel * max(abs(b), 1.0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf")
    ap.add_argument("--smi")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=10**9)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if bool(args.sdf) == bool(args.smi):
        ap.error("give exactly one of --sdf / --smi")

    stats = {f: {"molecules": 0, "molecules_differing": 0, "values": 0, "values_differing": 0} for f in FAMILIES}
    skipped = {"rdkit_unreadable": 0, "chematic_unreadable": 0, "getaway_multi_fragment": 0}
    examples: list[dict] = []
    seconds = {"rdkit": 0.0, "chematic": 0.0}
    compared = 0
    for ident, mol in source_mols(args):
        if mol is None or mol.GetNumConformers() == 0:
            skipped["rdkit_unreadable"] += 1
            continue
        block = Chem.MolToMolBlock(mol, forceV3000=mol.GetNumAtoms() > 999)
        rmol = Chem.MolFromMolBlock(block, removeHs=False)
        if rmol is None:
            skipped["rdkit_unreadable"] += 1
            continue
        try:
            cmol = chematic.from_mol_block(block)
        except Exception:  # noqa: BLE001 - counted, not hidden
            skipped["chematic_unreadable"] += 1
            examples.append({"id": ident, "family": "parse", "detail": "chematic could not read the MOL block"})
            continue
        coords = coords_from_block(block)
        compared += 1
        single = len(Chem.GetMolFrags(rmol)) == 1
        if not single:
            # RDKit's GETAWAY loops to its 1e8 "disconnected" distance (~30 s
            # per molecule); covered by a Rust unit test instead.
            skipped["getaway_multi_fragment"] += 1
        for fam in FAMILIES:
            if fam == "getaway" and not single:
                continue
            t0 = time.perf_counter()
            if fam == "autocorr3d":
                exp = list(rd.CalcAUTOCORR3D(rmol))
            elif fam == "rdf":
                exp = list(rd.CalcRDF(rmol))
            elif fam == "morse":
                exp = list(rd.CalcMORSE(rmol))
            elif fam == "whim":
                exp = list(rd.CalcWHIM(rmol))
            elif fam == "getaway":
                exp = list(rd.CalcGETAWAY(rmol))
            else:
                exp = [v for row in rd.CalcCoulombMat(rmol) for v in row]
            t1 = time.perf_counter()
            if fam == "autocorr3d":
                got = cmol.rdkit_autocorr3d(coords)
            elif fam == "rdf":
                got = cmol.rdkit_rdf(coords)
            elif fam == "morse":
                got = cmol.rdkit_morse(coords)
            elif fam == "whim":
                got = cmol.rdkit_whim(coords)
            elif fam == "getaway":
                got = cmol.rdkit_getaway(coords)
            else:
                got = [v for row in cmol.rdkit_coulomb_matrix(coords) for v in row]
            t2 = time.perf_counter()
            seconds["rdkit"] += t1 - t0
            seconds["chematic"] += t2 - t1
            rel = 1e-9 if fam == "coulomb" else None
            s = stats[fam]
            s["molecules"] += 1
            s["values"] += len(exp)
            if len(got) != len(exp):
                bad = [("length", len(got), len(exp))]
            else:
                bad = [(k, g, e) for k, (g, e) in enumerate(zip(got, exp)) if not same(g, e, rel)]
            if bad:
                s["molecules_differing"] += 1
                s["values_differing"] += len(bad)
                if len(examples) < 50:
                    examples.append({"id": ident, "family": fam, "first": [list(map(str, b)) for b in bad[:5]]})

    result = {
        "protocol": "benchmarks/2026-12-08-rdkit-3d-descriptors/PROTOCOL.md",
        "input": args.sdf or f"{args.smi}[{args.start}:{args.stop}]",
        "rdkit": rdBase.rdkitVersion,
        "chematic": getattr(chematic, "__version__", "unknown"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "molecules_compared": compared,
        "skipped": skipped,
        "families": stats,
        "seconds": {k: round(v, 3) for k, v in seconds.items()},
        "examples": examples,
        "pass": skipped["chematic_unreadable"] == 0
        and all(s["molecules_differing"] == 0 for s in stats.values()),
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print(json.dumps({k: result[k] for k in ("input", "molecules_compared", "skipped", "families", "pass")}, indent=2))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
