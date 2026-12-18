#!/usr/bin/env python3
"""Label one isotope in each already-exposed PDB-derived molecule."""
import json
from collections import Counter
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

root = Path(__file__).resolve().parents[2]
inputs = json.loads((root / 'validation/isotope-molmass-2026-12-18/cases.json').read_text())
isotopes = [(1, 2), (6, 13), (7, 15), (8, 18), (16, 34), (17, 37)]
counts = Counter()
rows = []
for case in inputs:
    mol = Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
    options = [(counts[z], z, mass, a.GetIdx()) for z, mass in isotopes
               for a in mol.GetAtoms() if a.GetAtomicNum() == z and a.GetIsotope() == 0]
    if not options:
        raise ValueError(f"no eligible atom in {case['name']}")
    _, z, mass, idx = min(options)
    mol.GetAtomWithIdx(idx).SetIsotope(mass)
    counts[z] += 1
    mol = Chem.RemoveHs(mol)
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    formula = rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True, abbreviateHIsotopes=False)
    rows.append({'name': case['name'], 'smiles': smiles, 'isotope': f'{mass}{Chem.GetPeriodicTable().GetElementSymbol(z)}', 'rdkit_formula': formula})
print(json.dumps(rows, indent=2))
