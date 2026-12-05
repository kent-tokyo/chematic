"""Recheck candidate graphs, stereochemistry and energies against pinned RDKit."""
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom

libs = {'libRDKitForceField.1.dylib': '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398',
        'libRDKitForceFieldHelpers.1.dylib': 'a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53',
        'libRDKitGraphMol.1.dylib': '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce',
        'libRDKitDistGeometry.1.dylib': 'ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c',
        'libRDKitDistGeomHelpers.1.dylib': '5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'}

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
    raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
for name, digest in libs.items():
    if sha(Path(rdkit.__file__).parent / '.dylibs' / name) != digest:
        raise SystemExit('library hash mismatch: ' + name)
RDLogger.DisableLog('rdApp.*')
candidate_path = Path(sys.argv[1])
candidate = json.loads(candidate_path.read_text())

def graph(mol):
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    'AROMATIC' if b.GetIsAromatic() else str(b.GetBondType())) for b in mol.GetBonds())
    return atoms, bonds

def stereo_errors(mol, expected_atoms, expected_bonds):
    copy = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(copy, 0, True)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    atom_errors = [i for i, value in expected_atoms.items() if not copy.GetAtomWithIdx(i).HasProp('_CIPCode') or copy.GetAtomWithIdx(i).GetProp('_CIPCode') != value]
    bond_errors = [i for i, value in expected_bonds.items() if str(copy.GetBondWithIdx(i).GetStereo()) != value]
    return {'atoms': atom_errors, 'bonds': bond_errors}

def with_coordinates(base, coords):
    mol = Chem.Mol(base)
    conf = Chem.Conformer(mol.GetNumAtoms()); conf.Set3D(True)
    for i, point in enumerate(coords): conf.SetAtomPosition(i, point)
    mol.AddConformer(conf)
    return mol

results = []
for c in candidate['rows']:
    row = {'index': c['index']}
    if 'error' in c:
        row['error'] = c['error']; results.append(row); continue
    mol = Chem.AddHs(Chem.MolFromSmiles(c['smiles']))
    raw_block = Chem.MolFromMolBlock(c['molblock'], removeHs=False, sanitize=False)
    block = Chem.MolFromMolBlock(c['molblock'], removeHs=False, sanitize=True)
    if block is None or raw_block is None or graph(block) != graph(mol):
        row['error'] = 'molblock_vs_input_graph_mismatch'; results.append(row); continue
    table_atoms = [(a[1], a[2]) for a in c['atom_table']]
    if table_atoms != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in block.GetAtoms()]:
        row['error'] = 'atom_table_vs_molblock_mismatch'; results.append(row); continue
    raw_bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())): str(b.GetBondType()) for b in raw_block.GetBonds()}
    normalized = {(i, j): kind for i, j, kind in graph(block)[1]}
    source_edges = {(min(b[0], b[1]), max(b[0], b[1])) for b in c['bond_table']}
    bonds_match = source_edges == set(raw_bonds)
    for a, b, kind, aromatic in c['bond_table']:
        edge = (min(a, b), max(a, b))
        if aromatic or kind == 'AROMATIC':
            bonds_match &= normalized.get(edge) == 'AROMATIC' and raw_bonds.get(edge) in ('SINGLE', 'DOUBLE', 'AROMATIC')
        else:
            bonds_match &= raw_bonds.get(edge) == ('SINGLE' if kind in ('UP', 'DOWN') else kind)
    if not bonds_match:
        row['error'] = 'bond_table_vs_molblock_mismatch'; results.append(row); continue
    expected_atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode') and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    expected_bonds = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds() if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    row['specified_atom_centers'] = len(expected_atoms); row['specified_bonds'] = len(expected_bonds)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
    row['rdkit'] = []; row['candidate'] = []
    for e in c['report']['entries']:
        item = {'seed': e['seed'], 'outcome': e['outcome'], 'energy': e['energy']}
        if e['coordinates'] is not None and props is not None:
            cmol = with_coordinates(mol, e['coordinates'])
            ff = AllChem.MMFFGetMoleculeForceField(cmol, props, ignoreInterfragInteractions=True)
            item['rdkit_energy_at_candidate'] = ff.CalcEnergy()
            item['stereo_errors'] = stereo_errors(cmol, expected_atoms, expected_bonds)
        row['candidate'].append(item)
    for seed in candidate['seeds']:
        r = {'seed': seed}
        m = Chem.Mol(mol); params = rdDistGeom.ETKDGv4(); params.randomSeed = seed; params.maxIterations = 5
        if rdDistGeom.EmbedMolecule(m, params) < 0:
            r['outcome'] = 'embedding_exhausted'
        elif props is None:
            r['outcome'] = 'mmff_unavailable'
        else:
            ff = AllChem.MMFFGetMoleculeForceField(m, props, ignoreInterfragInteractions=True)
            status = ff.Minimize(maxIts=500, forceTol=1e-4, energyTol=1e-6)
            energy = ff.CalcEnergy(); grad = ff.CalcGrad()
            errors = stereo_errors(m, expected_atoms, expected_bonds)
            r.update({'status': status, 'energy': energy, 'max_gradient': max(map(abs, grad), default=0.0), 'stereo_errors': errors})
            r['outcome'] = 'converged' if status == 0 and math.isfinite(energy) and all(math.isfinite(g) and abs(g) <= 0.01 for g in grad) and not (errors['atoms'] or errors['bonds']) else 'not_eligible'
        row['rdkit'].append(r)
    row['candidate_best_index'] = c['report']['best_index']
    eligible = [(j, x['energy']) for j, x in enumerate(row['candidate']) if x['outcome'] == 'converged' and math.isfinite(x['energy'])]
    expected_best = min(eligible, key=lambda x: (x[1], x[0]))[0] if eligible else None
    if expected_best != row['candidate_best_index']: row['ranking_error'] = True
    row['candidate_best'] = row['candidate'][expected_best]['energy'] if expected_best is not None else None
    best_rdkit = [x['energy'] for x in row['rdkit'] if x['outcome'] == 'converged']
    row['rdkit_best'] = min(best_rdkit) if best_rdkit else None
    results.append(row)
    print(f'{len(results)}/{len(candidate["rows"])}', flush=True)

comparable = [r for r in results if r.get('candidate_best') is not None and r.get('rdkit_best') is not None]
deltas = [r['candidate_best'] - r['rdkit_best'] for r in comparable]
checks = [x for r in results for x in r.get('candidate', []) if 'rdkit_energy_at_candidate' in x]
energy_errors = [abs(x['rdkit_energy_at_candidate'] - x['energy']) for x in checks if x['energy'] is not None]
summary = {'cases': len(results), 'graph_or_candidate_errors': sum('error' in r for r in results),
           'both_have_best': len(comparable), 'candidate_only_best': sum(r.get('candidate_best') is not None and r.get('rdkit_best') is None for r in results),
           'rdkit_only_best': sum(r.get('candidate_best') is None and r.get('rdkit_best') is not None for r in results),
           'neither_best': sum('error' not in r and r.get('candidate_best') is None and r.get('rdkit_best') is None for r in results),
           'candidate_lower_over_0_01': sum(d < -0.01 for d in deltas), 'within_0_01': sum(abs(d) <= 0.01 for d in deltas), 'candidate_higher_over_0_01': sum(d > 0.01 for d in deltas),
           'energy_checks': len(energy_errors), 'max_energy_delta_kcal_mol': max(energy_errors, default=None),
           'candidate_stereo_mismatches': sum(len(x['stereo_errors']['atoms']) + len(x['stereo_errors']['bonds']) for x in checks),
           'ranking_errors': sum(bool(r.get('ranking_error')) for r in results)}
output = {'rdkit_version': rdkit.__version__, 'platform': platform.platform(), 'candidate_sha256': sha(candidate_path),
          'script_sha256': sha(Path(__file__)), 'wheel_library_sha256': libs, 'summary': summary, 'rows': results}
Path(sys.argv[2]).write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
print(json.dumps(summary, indent=2))
