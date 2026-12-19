"""Compare partial charges for identical explicit-H graphs and coordinates."""
import argparse
import hashlib
import importlib
import json
import math
import platform
import sys
import zipfile
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--wheel', required=True, type=Path)
parser.add_argument('--source-revision', required=True)
args = parser.parse_args()
with zipfile.ZipFile(args.wheel) as wheel:
    extensions = [name for name in wheel.namelist() if name.endswith('.so') and '/chematic.' in name]
    if len(extensions) != 1:
        raise ValueError('expected one chematic extension in the supplied wheel')
    wheel_extension_hash = hashlib.sha256(wheel.read(extensions[0])).hexdigest()
installed = Path(importlib.import_module('chematic.chematic').__file__)
installed_hash = hashlib.sha256(installed.read_bytes()).hexdigest()
if installed_hash != wheel_extension_hash:
    raise ValueError('installed extension differs from the supplied wheel')
cases = json.loads((HERE / 'cases.json').read_text())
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
    'source_revision':args.source_revision,
    'wheel_sha256':hashlib.sha256(args.wheel.read_bytes()).hexdigest(),
    'installed_extension_sha256':installed_hash,
    'case_sha256':hashlib.sha256((HERE/'cases.json').read_bytes()).hexdigest()}, 'rows':rows}, indent=2, allow_nan=False))
sys.exit(any(row['status'] != 'compared' for row in rows))
