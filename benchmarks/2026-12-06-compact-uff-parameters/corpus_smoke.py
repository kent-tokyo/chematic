"""Exercise the compact API on an exposed subset without MMFF atom types."""
import collections
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from zipfile import ZipFile

import chematic
import chematic.chematic as native
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

RDLogger.DisableLog('rdApp.*')
corpus, wheel, output = map(Path, sys.argv[1:4])

def sha(data):
    return hashlib.sha256(data).hexdigest()

with ZipFile(wheel) as archive:
    modules = [s for s in archive.namelist() if s.startswith('chematic/chematic.') and s.endswith('.so')]
    if len(modules) != 1 or sha(archive.read(modules[0])) != sha(Path(native.__file__).read_bytes()):
        raise ValueError('loaded extension does not match wheel')

pool = {False: [], True: []}
for index, line in enumerate(corpus.read_text().splitlines()):
    smiles = line.split()[0]
    try:
        mol = chematic.from_smiles(smiles).add_hydrogens()
        if mol.atom_count > 60:
            continue
        try:
            mol.mmff94_numeric_atom_types()
            continue
        except ValueError:
            pass
        pool[mol.rdkit_uff_has_all_params()].append((index, smiles))
    except ValueError:
        continue
if any(len(group) < 10 for group in pool.values()):
    raise ValueError('expected at least ten inputs in each availability group')

counts = collections.Counter()
rows = []
for available, group in pool.items():
    for k in range(10):
        index, smiles = group[k * (len(group) - 1) // 9]
        mol = chematic.from_smiles(smiles).add_hydrogens()
        reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if [(a[1], a[2]) for a in mol.atom_table] != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in reference.GetAtoms()]:
            raise ValueError(f'indexed atom mismatch at {index}')
        edges = sorted(tuple(sorted((a, b))) for a, b, *_ in mol.bond_table)
        if edges != sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in reference.GetBonds()):
            raise ValueError(f'connectivity mismatch at {index}')
        if any(a.GetIsotope() for a in reference.GetAtoms()) or available != AllChem.UFFHasAllMoleculeParams(reference):
            raise ValueError(f'isotope or UFF availability mismatch at {index}')
        row = {'index': index, 'smiles': smiles, 'uff_available': available}
        try:
            result = mol.compact_conformer_ensemble(1, candidates=1, random_seed=42, max_iters=20)
            if result['embedded'] == 0:
                if result['force_field'] != 'NOT_EVALUATED' or result['conformers']:
                    raise ValueError(f'wrong empty metadata at {index}')
                outcome = 'no_embedding'
            else:
                if not available or result['force_field'] != 'UFF' or len(result['conformers']) != 1:
                    raise ValueError(f'wrong force field or count at {index}')
                conf = Chem.Conformer(reference.GetNumAtoms())
                candidate = result['conformers'][0]
                for i, xyz in enumerate(candidate['coordinates']):
                    conf.SetAtomPosition(i, xyz)
                reference.AddConformer(conf)
                energy = AllChem.UFFGetMoleculeForceField(reference).CalcEnergy()
                delta = candidate['energy'] - energy
                if not math.isfinite(delta) or abs(delta) >= 1e-6:
                    raise ValueError(f'UFF energy mismatch at {index}: {delta}')
                row['energy_difference'] = delta
                outcome = 'uff'
        except ValueError as exc:
            if available or 'UFF is missing parameters' not in str(exc):
                raise
            outcome = 'missing_uff_error'
        row['outcome'] = outcome
        counts[outcome] += 1
        rows.append(row)

report = {'corpus_sha256': sha(corpus.read_bytes()), 'wheel_sha256': sha(wheel.read_bytes()),
          'script_sha256': sha(Path(__file__).read_bytes()), 'rdkit': rdBase.rdkitVersion,
          'python': platform.python_version(), 'platform': platform.platform(),
          'pool_counts': {str(key): len(value) for key, value in pool.items()},
          'counts': dict(counts), 'rows': rows}
output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
print(json.dumps(dict(counts), sort_keys=True))
