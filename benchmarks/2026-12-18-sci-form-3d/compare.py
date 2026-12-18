"""Exploratory, single-conformer comparison; see README for scope."""
import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import chematic
import rdkit
import sci_form
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Geometry import Point3D

HERE = Path(__file__).resolve().parent
inputs = json.loads((HERE / 'input.json').read_text())
seed = 42


def heavy_reference(smiles, coordinates):
    mol = Chem.MolFromSmiles(smiles)
    count = mol.GetNumAtoms()
    if len(coordinates) < count:
        raise ValueError('too few atoms')
    conformer = Chem.Conformer(count)
    for i, xyz in enumerate(coordinates[:count]):
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError('non-finite coordinate')
        conformer.SetAtomPosition(i, Point3D(*xyz))
    mol.AddConformer(conformer)
    return mol


def run(name, smiles):
    start = time.perf_counter()
    if name == 'rdkit':
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv2()
        params.randomSeed = seed
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError('embedding failed')
        conf = mol.GetConformer()
        coords = [list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    elif name == 'chematic':
        mol = chematic.from_smiles(smiles).add_hydrogens()
        coords = mol.rdkit_embed(random_seed=seed, use_macrocycle_torsions=False, use_macrocycle_14_config=False)
    else:
        result = sci_form.embed(smiles, seed)
        expected = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if list(result.elements) != [a.GetAtomicNum() for a in expected.GetAtoms()]:
            raise ValueError('atom order or composition differs')
        coords = [result.coords[i:i+3] for i in range(0, len(result.coords), 3)]
    elapsed = time.perf_counter() - start
    return heavy_reference(smiles, coords), elapsed


rows = []
for index, case in enumerate(inputs):
    results, mols = {}, {}
    order = ['rdkit', 'chematic', 'sci_form']
    order = order[index % 3:] + order[:index % 3]
    for name in order:
        try:
            mol, elapsed = run(name, case['smiles'])
            results[name] = {'ok': True, 'seconds': elapsed}
            mols[name] = mol
        except Exception as exc:
            results[name] = {'ok': False, 'error': f'{type(exc).__name__}: {exc}'}
    for name in ['chematic', 'sci_form']:
        if name in mols and 'rdkit' in mols:
            try:
                results[name]['rmsd_vs_rdkit_angstrom'] = rdMolAlign.GetBestRMS(mols[name], mols['rdkit'])
            except Exception as exc:
                results[name]['alignment_error'] = str(exc)
    rows.append({**case, 'order': order, 'results': results})

record = {'environment': {'python': sys.version, 'platform': platform.platform(),
    'machine': platform.machine(), 'rdkit': rdkit.__version__,
    'sci_form': sci_form.__version__, 'chematic': chematic.__version__,
    'seed': seed, 'input_sha256': hashlib.sha256((HERE / 'input.json').read_bytes()).hexdigest(),
    'scope': 'one unoptimized conformer, single process, exploratory'}, 'rows': rows}
print(json.dumps(record, indent=2, allow_nan=False))
