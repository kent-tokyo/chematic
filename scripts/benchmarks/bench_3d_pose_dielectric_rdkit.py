#!/usr/bin/env python3
"""Development check: MMFF94 dielectric model vs crystal-pose recovery (RDKit only).

For each ligand of a ``fetch_pdb_recent_ligands.py`` SDF: 50 RDKit ETKDGv3
conformers (seed 42) from the SMILES, then for each dielectric setting
``model:constant`` (1 = constant, 2 = distance-dependent; ``noele`` = no
electrostatics) every conformer is minimized with RDKit MMFF94 (2000
iterations) under that setting. Two rankings are recorded: by the same
setting's energy (``keep``) and by the default constant ε = 1 energy at the
same geometry (``keepg``); both visit conformers by energy and keep one only
when its heavy-atom RMSD (``GetBestRMS``) to every kept one is ≥ 1.0 Å, up to 10.
``R`` is each conformer's symmetry-aware heavy-atom RMSD to the crystal pose.

Usage: bench_3d_pose_dielectric_rdkit.py SDF OUT.jsonl [CONFS] [SETTINGS]
then summarize with ``--summary OUT.jsonl``.
"""
import json
import multiprocessing as mp
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem import rdForceFieldHelpers as FH

RDLogger.DisableLog("rdApp.*")


def props(mol, setting):
    p = FH.MMFFGetMoleculeProperties(mol)
    if setting == "noele":
        p.SetMMFFEleTerm(False)
        return p
    model, constant = setting.split(":")
    p.SetMMFFDielectricModel(int(model))
    p.SetMMFFDielectricConstant(float(constant))
    return p


def one(job):
    blk, confs, settings = job
    ref = Chem.MolFromMolBlock(blk)
    if ref is None:
        return None
    refh = Chem.RemoveHs(ref)
    base = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(refh)))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    cids = list(AllChem.EmbedMultipleConfs(base, confs, params))
    if not cids or FH.MMFFGetMoleculeProperties(base) is None:
        return None
    res = {"name": blk.split("\n")[0]}
    for setting in settings:
        mol = Chem.Mol(base)
        pr = props(mol, setting)
        energy = []
        for c in cids:
            ff = FH.MMFFGetMoleculeForceField(mol, pr, confId=c)
            ff.Minimize(maxIts=2000)
            energy.append(ff.CalcEnergy())
        nh = Chem.RemoveHs(mol)
        rms = [rdMolAlign.GetBestRMS(nh, refh, prbId=c, maxMatches=2000) for c in cids]
        gp = FH.MMFFGetMoleculeProperties(mol)
        gas = [FH.MMFFGetMoleculeForceField(mol, gp, confId=c).CalcEnergy() for c in cids]
        cache = {}

        def pair(i, j):
            key = (min(i, j), max(i, j))
            if key not in cache:
                cache[key] = rdMolAlign.GetBestRMS(nh, nh, prbId=cids[i], refId=cids[j], maxMatches=50)
            return cache[key]

        def select(values):
            keep = []
            for i in sorted(range(len(cids)), key=lambda i: values[i]):
                if len(keep) >= 10:
                    break
                if all(pair(i, j) >= 1.0 for j in keep):
                    keep.append(i)
            return keep

        res[setting] = {"E": energy, "G": gas, "R": rms, "keep": select(energy), "keepg": select(gas)}
    return res


def summary(path):
    tot = {}
    for line in open(path):
        r = json.loads(line)
        for setting, a in r.items():
            if setting == "name":
                continue
            rms = a["R"]
            for kind in ("keep", "keepg"):
                for top in (1, 5, 10):
                    b = min(rms[i] for i in a[kind][:top])
                    t = tot.setdefault((setting, kind, top), [0, 0, 0])
                    t[0] += b <= 1
                    t[1] += b <= 2
                    t[2] += 1
            b = min(rms)
            t = tot.setdefault((setting, "all", 50), [0, 0, 0])
            t[0] += b <= 1
            t[1] += b <= 2
            t[2] += 1
    print("| setting | ranking | top | ≤1 Å | ≤2 Å | n |\n|---|---|---:|---:|---:|---:|")
    for (s, k, top), (a, b, n) in sorted(tot.items()):
        print(f"| {s} | {k} | {top} | {a} | {b} | {n} |")


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summary(sys.argv[2])
        sys.exit()
    confs = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    settings = (sys.argv[4] if len(sys.argv) > 4 else "1:1,2:4").split(",")
    blocks = [b for b in open(sys.argv[1]).read().split("$$$$\n") if b.strip()]
    with mp.Pool() as pool, open(sys.argv[2], "w") as out:
        for r in pool.imap(one, [(b, confs, settings) for b in blocks], chunksize=1):
            if r:
                out.write(json.dumps(r) + "\n")
