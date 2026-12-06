"""Screen the exposed recent-PDB set and exercise its MMFF-untyped cases."""
import collections
import hashlib
import json
import platform
import sys
from pathlib import Path
from zipfile import ZipFile

import chematic
import chematic.chematic as native
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

RDLogger.DisableLog('rdApp.*')
sdf, wheel, output = map(Path, sys.argv[1:4])

def sha(data):
    return hashlib.sha256(data).hexdigest()

with ZipFile(wheel) as archive:
    modules = [s for s in archive.namelist() if s.startswith('chematic/chematic.') and s.endswith('.so')]
    if len(modules) != 1 or sha(archive.read(modules[0])) != sha(Path(native.__file__).read_bytes()):
        raise ValueError('loaded extension does not match wheel')

counts = collections.Counter()
rows = []
for reference_pose in Chem.SDMolSupplier(str(sdf), removeHs=False):
    counts['input'] += 1
    if reference_pose is None:
        counts['sdf_parse_failed'] += 1
        continue
    name = reference_pose.GetProp('_Name')
    smiles = reference_pose.GetProp('smiles')
    row = {'name': name, 'smiles': smiles}
    try:
        reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
        candidate = chematic.from_smiles(smiles).add_hydrogens()
        if any(a.GetIsotope() for a in reference.GetAtoms()):
            row['outcome'] = 'isotope_excluded'
        elif [(a[1], a[2]) for a in candidate.atom_table] != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in reference.GetAtoms()]:
            row['outcome'] = 'atom_mismatch'
        elif sorted(tuple(sorted((a, b))) for a, b, *_ in candidate.bond_table) != sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in reference.GetBonds()):
            row['outcome'] = 'connectivity_mismatch'
        else:
            candidate_uff = candidate.rdkit_uff_has_all_params()
            rdkit_uff = AllChem.UFFHasAllMoleculeParams(reference)
            row.update(candidate_uff=candidate_uff, rdkit_uff=rdkit_uff)
            if candidate_uff != rdkit_uff:
                row['outcome'] = 'uff_availability_diff'
            else:
                try:
                    candidate.mmff94_numeric_atom_types()
                    row['outcome'] = 'mmff_types_available'
                except ValueError:
                    try:
                        result = candidate.compact_conformer_ensemble(1, candidates=1, random_seed=42, max_iters=20)
                        if result['embedded'] == 0:
                            if result['force_field'] != 'NOT_EVALUATED':
                                raise ValueError('wrong empty force-field metadata')
                            row['outcome'] = 'no_embedding'
                        elif candidate_uff and result['force_field'] == 'UFF' and result['conformers']:
                            row['outcome'] = 'uff_returned'
                        else:
                            raise ValueError('unexpected scored force field or empty result')
                    except ValueError as exc:
                        if candidate_uff or 'UFF is missing parameters' not in str(exc):
                            raise
                        row['outcome'] = 'missing_uff_error'
    except Exception as exc:
        row['outcome'] = 'error'
        row['error'] = f'{type(exc).__name__}: {exc}'
    counts[row['outcome']] += 1
    rows.append(row)

report = {'sdf_sha256': sha(sdf.read_bytes()), 'wheel_sha256': sha(wheel.read_bytes()),
          'script_sha256': sha(Path(__file__).read_bytes()), 'rdkit': rdBase.rdkitVersion,
          'python': platform.python_version(), 'platform': platform.platform(),
          'counts': dict(counts), 'rows': rows}
output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
print(json.dumps(dict(counts), sort_keys=True))
