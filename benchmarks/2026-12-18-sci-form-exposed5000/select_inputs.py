"""Select 5,000 seeded eligible molecules from the exposed 10k corpus."""
import hashlib
import json
import random
from pathlib import Path
from rdkit import Chem, rdBase

rdBase.DisableLog('rdApp.error')
root = Path(__file__).resolve().parents[2]
source = root / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
data = source.read_bytes()
expected = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
if hashlib.sha256(data).hexdigest() != expected:
    raise SystemExit('unexpected source hash')
allowed = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
seen, rows = set(), []
for index, line in enumerate(data.decode().splitlines()):
    smiles = line.strip().split()[0]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() > 25 or len(Chem.GetMolFrags(mol)) != 1:
        continue
    if not all(a.GetAtomicNum() in allowed for a in mol.GetAtoms()):
        continue
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    if canonical in seen:
        continue
    seen.add(canonical)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rows.append({'id': index, 'smiles': smiles, 'canonical_smiles': canonical,
                 'heavy_atoms': mol.GetNumHeavyAtoms(),
                 'specified_centers': sum(a.HasProp('_CIPCode') for a in mol.GetAtoms()),
                 'specified_ez_bonds': sum(str(b.GetStereo()) in ('STEREOE', 'STEREOZ') for b in mol.GetBonds())})
if len(rows) < 5000:
    raise SystemExit('fewer than 5,000 eligible structures')
selected = random.Random(20261218).sample(rows, 5000)
print(json.dumps({'source':str(source.relative_to(root)), 'source_sha256':expected,
                  'selection_seed':20261218, 'eligible':len(rows),
                  'selection':'5,000 sampled without replacement from unique sanitized one-fragment molecules <=25 heavy atoms with H/C/N/O/F/P/S/Cl/Br/I', 'rows':selected}, indent=2))
