"""Produce a reproducible SMILES input for each indexed PDB crystal ligand."""
import hashlib
import json
from pathlib import Path
from rdkit import Chem, rdBase

rdBase.DisableLog('rdApp.error')
source = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/pdb-ligands-2016h1-v7.sdf'
raw = source.read_bytes()
rows = []
for index, mol in enumerate(Chem.SDMolSupplier(str(source), removeHs=True)):
    if mol is None or mol.GetNumConformers() != 1:
        raise ValueError(f'invalid source molecule at {index}')
    smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    restored = Chem.MolFromSmiles(smiles)
    if restored is None or Chem.MolToSmiles(restored, canonical=True, isomericSmiles=True) != smiles:
        raise ValueError(f'SMILES round trip failed at {index}')
    rows.append({'id': index, 'name': mol.GetProp('_Name'), 'smiles': smiles})
if len(rows) != 300:
    raise ValueError(f'expected 300 molecules, got {len(rows)}')
print(json.dumps({'source':str(source.relative_to(source.parents[2])), 'source_sha256':hashlib.sha256(raw).hexdigest(), 'rdkit':rdBase.rdkitVersion, 'rows':rows}, indent=2))
