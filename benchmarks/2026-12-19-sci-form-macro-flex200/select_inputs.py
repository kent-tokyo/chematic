"""Select exposed macrocyclic and flexible molecules for exploratory comparison."""
import csv
import gzip
import hashlib
import json
import random
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import Lipinski

rdBase.DisableLog('rdApp.error')
here = Path(__file__).resolve().parent
root = here.parents[1]
index = here / 'macrocycle-index.csv'
flex = root / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
split = root / 'validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz'
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
assert digest(index) == 'cf408bbcbeed78fe8862f8f1ccf48a2714f18dcaad5b9ac1fa6c482f4d7155dc'
assert digest(flex) == 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
assert digest(split) == 'e7ed8dff46d366cce15f90cc0504c1044b6e5544a26acd4fb9de2f6db2713795'
development = {r['name'] for r in json.loads(gzip.decompress(split.read_bytes()))['rows'] if r['split'] == 'development'}
allowed = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
def eligible(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or mol.GetNumHeavyAtoms() > 60:
        return None
    if any(a.GetAtomicNum() not in allowed for a in mol.GetAtoms()):
        return None
    return mol
rng = random.Random(20261219)
macro, seen = [], set()
with index.open(newline='') as f:
    for row in csv.DictReader(f):
        if row['case_id'] not in development:
            continue
        smiles = row['unprotonated_isomeric_smiles']
        mol = eligible(smiles)
        if mol is None:
            continue
        canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
        if canonical in seen:
            continue
        seen.add(canonical)
        macro.append({'id':row['case_id'], 'smiles':smiles, 'group':'macrocycle',
                      'heavy_atoms':mol.GetNumHeavyAtoms(), 'primary_ring_size':int(row['primary_ring_size']),
                      'rotatable_bonds':Lipinski.NumRotatableBonds(mol)})
if len(macro) < 100:
    raise SystemExit(f'only {len(macro)} eligible macrocycles')
selected_macro = rng.sample(macro, 100)
flexible, seen = [], {Chem.MolToSmiles(Chem.MolFromSmiles(r['smiles']), isomericSmiles=True) for r in selected_macro}
for i,line in enumerate(flex.read_text().splitlines()):
    smiles = line.split()[0]
    mol = eligible(smiles)
    if mol is None or Lipinski.NumRotatableBonds(mol) < 8:
        continue
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    if canonical in seen:
        continue
    seen.add(canonical)
    flexible.append({'id':f'rdkit-js-{i}', 'smiles':smiles, 'group':'flexible',
                     'heavy_atoms':mol.GetNumHeavyAtoms(), 'rotatable_bonds':Lipinski.NumRotatableBonds(mol)})
if len(flexible) < 100:
    raise SystemExit(f'only {len(flexible)} eligible flexible molecules')
rows = selected_macro + rng.sample(flexible, 100)
print(json.dumps({'rdkit_version':rdBase.rdkitVersion, 'seed':20261219,
                  'macro_eligible':len(macro), 'flexible_eligible':len(flexible),
                  'sources_sha256':{'index':digest(index),'split':digest(split),'flexible':digest(flex)},
                  'rows':rows}, indent=2))
