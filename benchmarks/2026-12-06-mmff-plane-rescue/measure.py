"""Compare two consistent-plane minimizers on previously exposed v4 poses."""
import collections
import gzip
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

RDLogger.DisableLog('rdApp.*')
base = Path('benchmarks/2026-12-06-etkdg-v4-python-wasm')
manifest = base / 'druglike-492.json'
coordinates = base / 'rdkit-492-macos-arm64.json.gz'
wheel, destination = map(Path, sys.argv[1:3])
cases = json.loads(manifest.read_text())['cases']
rows = json.load(gzip.open(coordinates, 'rt'))['rows']
if len(cases) != len(rows):
    raise ValueError('manifest and coordinate counts differ')

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

with ZipFile(wheel) as archive:
    modules = [name for name in archive.namelist() if name.startswith('chematic/chematic.') and name.endswith('.so')]
    if len(modules) != 1 or hashlib.sha256(archive.read(modules[0])).hexdigest() != sha(Path(native.__file__)):
        raise ValueError('loaded chematic extension does not match supplied wheel')

def graph(mol):
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsAromatic()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()), b.GetIsAromatic()) for b in mol.GetBonds())
    return atoms, bonds

def candidate_graph(mol):
    rw = Chem.RWMol()
    for _, atomic_num, charge, aromatic, _, _, _ in mol.atom_table:
        atom = Chem.Atom(atomic_num)
        atom.SetFormalCharge(charge)
        atom.SetNoImplicit(True)
        atom.SetIsAromatic(aromatic)
        rw.AddAtom(atom)
    kinds = {'SINGLE': Chem.BondType.SINGLE, 'DOUBLE': Chem.BondType.DOUBLE,
             'TRIPLE': Chem.BondType.TRIPLE, 'AROMATIC': Chem.BondType.AROMATIC}
    for a, b, kind, aromatic in mol.bond_table:
        rw.AddBond(a, b, kinds[kind])
        rw.GetBondBetweenAtoms(a, b).SetIsAromatic(aromatic)
    result = rw.GetMol()
    Chem.SanitizeMol(result)
    return graph(result)

def specified(mol):
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    bonds = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds() if str(b.GetStereo()) in ('STEREOE', 'STEREOZ')}
    return atoms, bonds

def stereo_errors(reference, expected, coords):
    mol = Chem.Mol(reference)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coords):
        conf.SetAtomPosition(i, xyz)
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, 0, True)
    atoms, bonds = specified(mol)
    return ([i for i, label in expected[0].items() if atoms.get(i) != label],
            [i for i, label in expected[1].items() if bonds.get(i) != label])

counts = collections.Counter()
results = []
for case, row in zip(cases, rows):
    if case['index'] != row['index']:
        raise ValueError('mismatched indices')
    entry = {'index': case['index']}
    counts['selected'] += 1
    try:
        if not row['ok']:
            entry['excluded'] = 'embedding_failed'
        else:
            ref = Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
            if any(a.GetIsotope() for a in ref.GetAtoms()):
                entry['excluded'] = 'isotope_not_verified'
            else:
                mol = chematic.from_smiles(case['smiles']).add_hydrogens()
                if [a.GetAtomicNum() for a in ref.GetAtoms()] != row['atoms'] or graph(ref) != candidate_graph(mol):
                    entry['excluded'] = 'indexed_graph_mismatch'
                else:
                    expected = specified(ref)
                    before = stereo_errors(ref, expected, row['coordinates'])
                    field = mol.mmff_force_field(row['coordinates'])
                    initial = field.energy()
                    status, _ = field.minimize_with_consistent_planes_(200)
                    energy = field.energy()
                    final = field.positions
                    if not math.isfinite(initial) or not math.isfinite(energy) or any(not math.isfinite(x) for p in final for x in p):
                        raise ValueError('nonfinite output')
                    after = stereo_errors(ref, expected, final)
                    gradient = field.gradient_with_consistent_planes()
                    entry.update(status=status, initial_energy=initial, final_energy=energy,
                                 max_gradient=max(abs(x) for p in gradient for x in p),
                                 expected_stereo_counts=[len(expected[0]), len(expected[1])],
                                 initial_stereo_errors=before, final_stereo_errors=after)
                    counts['compared'] += 1
                    counts[f'status_{status}'] += 1
    except Exception as exc:
        entry['error'] = f'{type(exc).__name__}: {exc}'
    if 'excluded' in entry:
        counts[entry['excluded']] += 1
    if 'error' in entry:
        counts['error'] += 1
    results.append(entry)

report = {'wheel_sha256': sha(wheel), 'manifest_sha256': sha(manifest),
          'coordinates_sha256': sha(coordinates), 'script_sha256': sha(Path(__file__)),
          'python': platform.python_version(), 'platform': platform.platform(),
          'rdkit': rdBase.rdkitVersion, 'max_iterations': 200,
          'counts': dict(counts), 'rows': results}
destination.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
print(json.dumps(dict(counts), sort_keys=True), flush=True)
