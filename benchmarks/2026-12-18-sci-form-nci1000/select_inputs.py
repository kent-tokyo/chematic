"""Select the first 1,000 unique, small organic NCI structures from RDKit."""
import hashlib
import json
from pathlib import Path
from rdkit import Chem, RDConfig, rdBase
rdBase.DisableLog('rdApp.error')
source = Path(RDConfig.RDDataDir) / 'NCI' / 'first_5K.smi'
data = source.read_bytes()
expected = '91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def'
if hashlib.sha256(data).hexdigest() != expected:
    raise SystemExit('unexpected NCI file; use the pinned RDKit 2025.09.3 dataset')
seen, selected = set(), []
allowed = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
for line in data.decode().splitlines():
    smiles, identifier = line.split()[:2]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or mol.GetNumHeavyAtoms() > 25:
        continue
    if not all(atom.GetAtomicNum() in allowed for atom in mol.GetAtoms()) or not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
        continue
    key = Chem.MolToSmiles(mol, isomericSmiles=True)
    if key in seen:
        continue
    seen.add(key)
    selected.append({'nci_id': identifier, 'smiles': smiles, 'canonical_smiles': key})
    if len(selected) == 1000:
        break
if len(selected) != 1000:
    raise SystemExit('insufficient eligible structures')
print(json.dumps({'source_sha256': expected, 'selection': 'first 1000 distinct sanitized single-fragment organic molecules, <=25 heavy atoms; H,C,N,O,F,P,S,Cl,Br,I only', 'rows': selected}, indent=2))
