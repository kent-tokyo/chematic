"""Check compact UFF output against a pinned local RDKit on eight cases."""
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
wheel, output = map(Path, sys.argv[1:3])

def sha(data):
    return hashlib.sha256(data).hexdigest()

with ZipFile(wheel) as archive:
    modules = [s for s in archive.namelist() if s.startswith('chematic/chematic.') and s.endswith('.so')]
    if len(modules) != 1 or sha(archive.read(modules[0])) != sha(Path(native.__file__).read_bytes()):
        raise ValueError('loaded extension does not match wheel')

rows = []
for smiles in ('B(O)(O)O', 'C[Se]C', 'C[Hg]C', 'C[Bi](C)C', 'C[Xe]', '[Xe]', '[Co]', '[Rn]'):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
    atoms = [(a[1], a[2]) for a in mol.atom_table]
    assert atoms == [(a.GetAtomicNum(), a.GetFormalCharge()) for a in reference.GetAtoms()]
    actual_bonds = sorted((min(a, b), max(a, b), order) for a, b, order, _ in mol.bond_table)
    expected_bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in reference.GetBonds())
    assert actual_bonds == expected_bonds
    candidate_has_uff = mol.rdkit_uff_has_all_params()
    rdkit_has_uff = AllChem.UFFHasAllMoleculeParams(reference)
    assert candidate_has_uff == rdkit_has_uff
    row = {'smiles': smiles, 'uff_available': candidate_has_uff}
    if not candidate_has_uff:
        try:
            mol.compact_conformer_ensemble(1, candidates=1, max_iters=100)
        except ValueError as exc:
            row['error'] = str(exc)
            assert 'UFF is missing parameters' in row['error']
        else:
            raise AssertionError(f'{smiles}: incomplete UFF accepted')
    else:
        result = mol.compact_conformer_ensemble(1, candidates=1, max_iters=100)
        assert result['force_field'] == 'UFF' and len(result['conformers']) == 1
        candidate = result['conformers'][0]
        conf = Chem.Conformer(reference.GetNumAtoms())
        for i, xyz in enumerate(candidate['coordinates']):
            conf.SetAtomPosition(i, xyz)
        reference.AddConformer(conf)
        energy = AllChem.UFFGetMoleculeForceField(reference).CalcEnergy()
        difference = candidate['energy'] - energy
        assert math.isfinite(difference) and abs(difference) < 1e-8
        row.update(status=candidate['converged'], energy=candidate['energy'], rdkit_energy=energy,
                   difference=difference)
    rows.append(row)

report = {'candidate_wheel_sha256': sha(wheel.read_bytes()), 'script_sha256': sha(Path(__file__).read_bytes()),
          'python': platform.python_version(), 'platform': platform.platform(),
          'rdkit': rdBase.rdkitVersion, 'rows': rows}
output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
print('validated', len(rows), 'cases')
