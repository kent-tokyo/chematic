#!/usr/bin/env python3
"""ETKDG + MMFF94 ensembles by structural category, chematic versus RDKit.

For each molecule in a ``category<TAB>name<TAB>SMILES`` corpus, both
toolkits embed ``--confs`` ETKDGv3 conformers (seed 42) and optimize each
with MMFF94 (``--mmff-iters``). Every returned conformer is then scored with
the same RDKit build:

* ``n`` / ``converged``: conformers returned and MMFF status 0;
* ``stereo_ok``: conformers whose 3D-perceived CIP labels and E/Z agree with
  every stereo element declared in the SMILES (undeclared centres ignored);
* ``min_energy``: lowest MMFF94 energy, recomputed by RDKit on the returned
  coordinates so both arms use one energy function;
* ``coverage``: for each RDKit conformer, the lowest symmetry-aware
  heavy-atom RMS (``GetBestRMS``) to any chematic conformer; median and max;
* ``seconds``: wall time of embedding plus optimization, one thread each
  (``RAYON_NUM_THREADS=1`` for chematic, ``numThreads=1`` for RDKit).

This is a development-set comparison with RDKit as the reference. It does not
score against experimental structures.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import statistics
import sys
import time

os.environ.setdefault("RAYON_NUM_THREADS", "1")

import chematic  # noqa: E402
import rdkit  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem, rdMolAlign  # noqa: E402

RDLogger.DisableLog("rdApp.*")
SEED = 42


def declared_stereo(mol):
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}
    bonds = {b.GetIdx(): b.GetStereo() for b in m.GetBonds()
             if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    return atoms, bonds


def stereo_ok(template, coords, atoms, bonds):
    m = with_coords(template, [coords])
    Chem.AssignStereochemistryFrom3D(m)
    for idx, label in atoms.items():
        a = m.GetAtomWithIdx(idx)
        if not a.HasProp("_CIPCode") or a.GetProp("_CIPCode") != label:
            return False
    return all(m.GetBondWithIdx(idx).GetStereo() == want for idx, want in bonds.items())


def with_coords(template, conformers):
    m = Chem.Mol(template)
    m.RemoveAllConformers()
    for coords in conformers:
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, p in enumerate(coords):
            conf.SetAtomPosition(i, p)
        m.AddConformer(conf, assignId=True)
    return m


def run_rdkit(template, confs, iters):
    m = Chem.Mol(template)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 1
    start = time.perf_counter()
    ids = list(AllChem.EmbedMultipleConfs(m, confs, params))
    results = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=iters, numThreads=1) if ids else []
    seconds = time.perf_counter() - start
    coords = [[list(m.GetConformer(i).GetAtomPosition(a)) for a in range(m.GetNumAtoms())]
              for i in ids]
    return coords, [status for status, _ in results], seconds


def run_chematic(smiles, confs, iters):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    start = time.perf_counter()
    out = mol.etkdg_embed_multiple_confs_mmff_corrected(confs, random_seed=SEED,
                                                       max_mmff_iters=iters)
    seconds = time.perf_counter() - start
    return [o[2] for o in out], [o[0] for o in out], seconds, [a[1] for a in mol.atom_table]


def score(template, coords, statuses, seconds, atoms, bonds, props):
    energies = []
    for c in coords:
        mol = with_coords(template, [c])  # keep alive: the field borrows it
        ff = AllChem.MMFFGetMoleculeForceField(mol, props)
        energies.append(ff.CalcEnergy())
    return {
        "n": len(coords),
        "converged": sum(s == 0 for s in statuses),
        "stereo_ok": sum(stereo_ok(template, c, atoms, bonds) for c in coords),
        "min_energy": min(energies) if energies else None,
        "seconds": seconds,
    }


def coverage(template, ours, theirs):
    if not ours or not theirs:
        return None
    probe = Chem.RemoveHs(with_coords(template, ours))
    ref = Chem.RemoveHs(with_coords(template, theirs))
    best = [min(rdMolAlign.GetBestRMS(probe, ref, prbId=p.GetId(), refId=r.GetId(), maxMatches=2000)
                for p in probe.GetConformers()) for r in ref.GetConformers()]
    return {"median": statistics.median(best), "max": max(best)}


def summarize(rows):
    out = {}
    for cat in dict.fromkeys(r["category"] for r in rows):
        group = [r for r in rows if r["category"] == cat]
        summary = {"molecules": len(group)}
        for arm in ("chematic", "rdkit"):
            ok = [r[arm] for r in group if "error" not in r[arm]]
            summary[arm] = {
                "errors": len(group) - len(ok),
                "conformers": sum(x["n"] for x in ok),
                "converged": sum(x["converged"] for x in ok),
                "stereo_ok": sum(x["stereo_ok"] for x in ok),
                "seconds": round(sum(x["seconds"] for x in ok), 3),
            }
        deltas = [r["chematic"]["min_energy"] - r["rdkit"]["min_energy"] for r in group
                  if r["chematic"].get("min_energy") is not None
                  and r["rdkit"].get("min_energy") is not None]
        summary["min_energy_delta"] = {
            "within_0.01": sum(abs(d) <= 0.01 for d in deltas),
            "chematic_lower": sum(d < -0.01 for d in deltas),
            "rdkit_lower": sum(d > 0.01 for d in deltas),
        }
        covs = [r["coverage"]["median"] for r in group if r.get("coverage")]
        summary["coverage_median_of_medians"] = statistics.median(covs) if covs else None
        out[cat] = summary
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--corpus", required=True)
    ap.add_argument("--confs", type=int, default=10)
    ap.add_argument("--mmff-iters", type=int, default=2000)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    rows = []
    for line in open(args.corpus):
        category, name, smiles = line.rstrip("\n").split("\t")
        template = Chem.AddHs(Chem.MolFromSmiles(smiles))
        props = AllChem.MMFFGetMoleculeProperties(template)
        atoms, bonds = declared_stereo(template)
        row = {"category": category, "name": name, "smiles": smiles,
               "declared_stereo": len(atoms) + len(bonds)}
        theirs = []
        try:
            theirs, statuses, seconds = run_rdkit(template, args.confs, args.mmff_iters)
            row["rdkit"] = score(template, theirs, statuses, seconds, atoms, bonds, props)
        except Exception as error:  # failures stay visible
            row["rdkit"] = {"error": f"{type(error).__name__}: {error}"[:200]}
        try:
            ours, statuses, seconds, elements = run_chematic(smiles, args.confs, args.mmff_iters)
            if elements != [a.GetAtomicNum() for a in template.GetAtoms()]:
                raise ValueError("atom order differs from RDKit AddHs")
            row["chematic"] = score(template, ours, statuses, seconds, atoms, bonds, props)
            row["coverage"] = coverage(template, ours, theirs)
        except Exception as error:
            row["chematic"] = {"error": f"{type(error).__name__}: {error}"[:200]}
        rows.append(row)
        print(json.dumps(row), file=sys.stderr, flush=True)
    report = {
        "versions": {"chematic": chematic.__version__, "rdkit": rdkit.__version__,
                     "python": platform.python_version(), "machine": platform.machine()},
        "options": {"confs": args.confs, "mmff_iters": args.mmff_iters, "seed": SEED,
                    "threads": 1, "corpus": args.corpus},
        "summary": summarize(rows),
        "rows": rows,
    }
    with open(args.output, "w") as fh:
        json.dump(report, fh, indent=1, default=lambda x: None if isinstance(x, float) and math.isnan(x) else x)
        fh.write("\n")


if __name__ == "__main__":
    main()
