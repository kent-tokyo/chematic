"""Compare partial charges for identical explicit-H graphs and coordinates."""
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

HERE = Path(__file__).resolve().parent
cases = json.loads((HERE / 'cases.json').read_text())
cases += [{'name':'hydroxide','smiles':'[OH-]'}, {'name':'ammonium','smiles':'[NH4+]'},
          {'name':'sodium','smiles':'[Na+]'}, {'name':'chloride','smiles':'[Cl-]'}]
def gasteiger(mol):
    AllChem.ComputeGasteigerCharges(mol)
    return [a.GetDoubleProp('_GasteigerCharge') for a in mol.GetAtoms()]


rows = []
for case in cases:
    row = dict(case)
    try:
        rd = Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
        cm = chematic.from_smiles(case['smiles']).add_hydrogens()
        z = [atom.GetAtomicNum() for atom in rd.GetAtoms()]
        rb = sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),str(b.GetBondType())) for b in rd.GetBonds())
        cb = sorted((min(a,b),max(a,b),kind) for a,b,kind,_ in cm.bond_table)
        if (z != [atom[1] for atom in cm.atom_table] or rb != cb
            or [a.GetFormalCharge() for a in rd.GetAtoms()] != cm.formal_charge_per_atom()):
            row['status'] = 'graph_mismatch'
            rows.append(row)
            continue
        row['formal_charge'] = sum(a.GetFormalCharge() for a in rd.GetAtoms())
        if AllChem.EmbedMolecule(rd, randomSeed=42) != 0:
            row['status'] = 'embedding_failed'
            rows.append(row)
            continue
        conf = rd.GetConformer()
        coords = [list(conf.GetAtomPosition(i)) for i in range(rd.GetNumAtoms())]
        for name, function in [('chematic_eem', lambda: cm.eem_charges(coords)),
                               ('rdkit_eem', lambda: rdMolDescriptors.CalcEEMcharges(rd)),
                               ('chematic_gasteiger', lambda: cm.gasteiger_charges()),
                               ('rdkit_gasteiger', lambda: gasteiger(rd))]:
            try:
                values = list(function())
                if len(values) != len(z) or not all(math.isfinite(v) for v in values):
                    raise ValueError('nonfinite charge or wrong length')
                row[name] = {'sum':sum(values), 'charges':values}
            except Exception as exc:
                row[name] = {'error':f'{type(exc).__name__}: {exc}'}
        for method in ['eem','gasteiger']:
            left, right = row['chematic_'+method], row['rdkit_'+method]
            if 'charges' in left and 'charges' in right:
                row[method+'_max_abs_delta'] = max(abs(a-b) for a,b in zip(left['charges'],right['charges']))
        row['status'] = 'compared'
    except Exception as exc:
        row.update(status='error', error=f'{type(exc).__name__}: {exc}')
    rows.append(row)

print(json.dumps({'environment':{'python':sys.version,'platform':platform.platform(),
    'chematic':chematic.__version__,'rdkit':rdkit.__version__,'seed':42,
    'case_sha256':hashlib.sha256((HERE/'cases.json').read_bytes()).hexdigest()}, 'rows':rows}, indent=2, allow_nan=False))
