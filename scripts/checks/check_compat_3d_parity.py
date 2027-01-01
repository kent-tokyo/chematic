#!/usr/bin/env python3
"""Compare 3D programs under ``chematic.rdkit_compat`` with RDKit, molecule by molecule.

For each molecule both toolkits add hydrogens, embed three conformers with one
seed, optimize them with MMFF94 and with UFF, and align them: RMSD fits with and
without symmetry, a scaffold onto its parent molecule, and shape overlap with the previous
molecule. Statuses, energies, RMSDs, scores and final coordinates are compared.

    python scripts/checks/check_compat_3d_parity.py [--limit 100]
"""

from __future__ import annotations

import argparse
import collections
import json
import multiprocessing
from pathlib import Path

import numpy

CORPUS = Path(__file__).resolve().parents[2] / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
SEED = 42
#: Ångström, kcal/mol (relative for energies) and shape scores.
TOLERANCE = 1e-3


def embedded(chem, allchem, smiles):
    mol = chem.AddHs(chem.MolFromSmiles(smiles))
    ids = list(allchem.EmbedMultipleConfs(mol, 3, randomSeed=SEED))
    return mol, ids


def positions(mol):
    return [c.GetPositions() for c in mol.GetConformers()]


def program(chem, allchem, align, shape, smiles, scaffold, previous):
    """``{step: value}``, in order; a later step uses the coordinates of an earlier one."""
    out = {}
    mol, ids = embedded(chem, allchem, smiles)
    out["embed"] = (ids, positions(mol))
    if len(ids) < 3:
        return out
    uff, _ = embedded(chem, allchem, smiles)
    if allchem.UFFHasAllMoleculeParams(uff):
        out["UFFOptimizeMoleculeConfs"] = (allchem.UFFOptimizeMoleculeConfs(uff), positions(uff))
    if allchem.MMFFHasAllMoleculeParams(mol):
        out["MMFFOptimizeMoleculeConfs"] = (allchem.MMFFOptimizeMoleculeConfs(mol), positions(mol))
        # RDKit leaves its molecule Kekulized here, which changes the shape colours below.
        chem.SanitizeMol(mol)
    heavy = chem.RemoveHs(mol)
    out["RemoveHs"] = positions(heavy)
    out["CalcRMS"] = align.CalcRMS(heavy, heavy, 1, 0)
    out["GetAllConformerBestRMS"] = list(align.GetAllConformerBestRMS(heavy))
    out["GetBestRMS"] = (align.GetBestRMS(heavy, heavy, 1, 0), positions(heavy))
    rms = []
    align.AlignMolConformers(heavy, RMSlist=rms)
    out["AlignMolConformers"] = (rms, positions(heavy))
    out["GetConformerRMSMatrix"] = list(allchem.GetConformerRMSMatrix(heavy))
    if scaffold:
        core = chem.RemoveHs(embedded(chem, allchem, scaffold)[0])
        out["AlignMol"] = (align.AlignMol(core, heavy), positions(core))
        out["GetBestRMS, scaffold"] = align.GetBestRMS(core, heavy)
    other, other_ids = embedded(chem, allchem, previous)
    if other_ids:
        try:
            scores = list(shape.AlignMol(mol, other))
        except ValueError:  # no radius for a metal; a refusal by one side only is "missing"
            return out
        out["rdShapeAlign.AlignMol"] = (scores, positions(other)[0])
    return out


def difference(a, b) -> float:
    """The largest difference; infinite when the shapes differ."""
    if isinstance(a, (list, tuple)):
        if len(a) != len(b):
            return float("inf")
        return max((difference(x, y) for x, y in zip(a, b)), default=0.0)
    if isinstance(a, numpy.ndarray):
        return float(abs(a - b).max()) if a.shape == b.shape else float("inf")
    if isinstance(a, int) and isinstance(b, int):
        return 0.0 if a == b else float("inf")
    return abs(a - b) / max(1.0, abs(a))


def compare(task):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdMolAlign, rdShapeAlign
    from chematic import rdkit_compat as compat

    RDLogger.DisableLog("rdApp.*")
    smiles = task[0]
    expected = program(Chem, AllChem, rdMolAlign, rdShapeAlign, *task)
    try:
        got = program(compat, compat.AllChem, compat.rdMolAlign, compat.rdShapeAlign, *task)
    except Exception as error:
        return smiles, {"program": f"{type(error).__name__}: {error}"}
    return smiles, compare_steps(expected, got)


def compare_steps(expected, got):
    """Count a step as missing if only one toolkit ran it."""
    return {
        step: difference(expected[step], got[step]) if step in expected and step in got else "missing"
        for step in expected | got
    }


def tasks(limit: int):
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")
    smiles = []
    for line in CORPUS.read_text().splitlines():
        mol = Chem.MolFromSmiles(line.split()[0]) if line.strip() else None
        if mol is not None and 5 <= mol.GetNumHeavyAtoms() <= 40 and "." not in line.split()[0]:
            smiles.append(line.split()[0])
    smiles = smiles[:: max(1, len(smiles) // limit)][:limit]
    for i, text in enumerate(smiles):
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(text)
        core = Chem.MolFromSmiles(scaffold) if scaffold else None
        # Only scaffolds that still match: removing a substituent can change the aromatic atoms.
        if core is None or not Chem.MolFromSmiles(text).HasSubstructMatch(core):
            scaffold = ""
        yield text, scaffold, smiles[i - 1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--jobs", type=int, default=multiprocessing.cpu_count())
    parser.add_argument("--output", type=Path, help="write the counts as JSON")
    args = parser.parse_args()
    compared, largest, failures = collections.Counter(), collections.defaultdict(float), []
    with multiprocessing.Pool(args.jobs) as pool:
        for smiles, steps in pool.imap(compare, list(tasks(args.limit))):
            for step, value in steps.items():
                compared[step] += 1
                if isinstance(value, str) or not value <= TOLERANCE:
                    failures.append((step, smiles, value))
                else:
                    largest[step] = max(largest[step], value)
    bad = collections.Counter(step for step, *_ in failures)
    for step, count in compared.items():
        print(f"{step}: {count - bad[step]}/{count} agree, largest accepted difference {largest[step]:.1e}")
    for step, smiles, value in failures[:40]:
        print(f"DIFFERENT {step}: {smiles} ({value})")
    if args.output:
        args.output.write_text(json.dumps({
            "limit": args.limit, "seed": SEED, "tolerance": TOLERANCE,
            "compared": dict(compared), "different": dict(bad),
            "largest_accepted_difference": dict(largest), "failures": failures,
        }, indent=1) + "\n", encoding="utf-8")
    return 1 if failures or not compared else 0


if __name__ == "__main__":
    raise SystemExit(main())
