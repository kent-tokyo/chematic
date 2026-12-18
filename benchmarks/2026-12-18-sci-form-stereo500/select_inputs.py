"""Select 500 previously exposed stereo-specified small molecules."""
import hashlib
import json
from pathlib import Path
from rdkit import Chem, rdBase

rdBase.DisableLog('rdApp.error')
source = Path(__file__).resolve().parents[2] / 'scripts/fixtures/chembl_accuracy_corpus_4999.smi'
data = source.read_bytes()
expected = '1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e'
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
    centers = sum(atom.HasProp('_CIPCode') for atom in mol.GetAtoms())
    ez = sum(str(bond.GetStereo()) in ('STEREOE', 'STEREOZ') for bond in mol.GetBonds())
    if not centers and not ez:
        continue
    rows.append({'id': index, 'smiles': smiles, 'canonical_smiles': canonical, 'specified_centers': centers, 'specified_ez_bonds': ez})
    if len(rows) == 500:
        break
if len(rows) != 500:
    raise SystemExit('fewer than 500 eligible structures')
print(json.dumps({'source': str(source.relative_to(source.parents[2])), 'source_sha256': expected, 'selection': 'first 500 distinct single-fragment structures, <=25 heavy atoms, H/C/N/O/F/P/S/Cl/Br/I, at least one RDKit-assigned CIP or E/Z label', 'rows': rows}, indent=2))
