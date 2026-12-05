"""Evaluate saved chematic seeds and matched RDKit seeds on exposed records."""
import argparse
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
import zipfile

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom, rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/validation'))
sys.path.insert(0, str(ROOT / 'scripts/benchmarks'))
from etdg_v4_sequential_differential import labels, inferred, stereo
from platinum_geometry import check_geometry, prepare_geometry_checks

LIBRARIES = {'libRDKitForceField.1.dylib': '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398',
             'libRDKitForceFieldHelpers.1.dylib': 'a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53',
             'libRDKitGraphMol.1.dylib': '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce',
             'libRDKitDistGeometry.1.dylib': 'ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c',
             'libRDKitDistGeomHelpers.1.dylib': '5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'}
CANDIDATE_EXTENSION = '9c0d3df3726bba817e14823aaa82248d2dd4395ccfcfda8f43fbb30f59fa1ca4'
RDKIT_WHEEL = '05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab'
EXTENSIONS = ('Chem/rdchem.so', 'Chem/rdDistGeom.so', 'Chem/rdMolAlign.so',
              'Chem/rdForceFieldHelpers.so', 'Chem/rdCIPLabeler.so')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def graph(mol):
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    'AROMATIC' if b.GetIsAromatic() else str(b.GetBondType())) for b in mol.GetBonds())
    return atoms, bonds


def candidate_graph(row, expected):
    """Verify indexed graph, not just an atom-count match."""
    raw = Chem.MolFromMolBlock(row['molblock'], removeHs=False, sanitize=False)
    block = Chem.MolFromMolBlock(row['molblock'], removeHs=False, sanitize=True)
    if raw is None or block is None or graph(block) != graph(expected):
        return False
    if [(a[1], a[2]) for a in row['atom_table']] != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in block.GetAtoms()]:
        return False
    raw_bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())):
                 str(b.GetBondType()) for b in raw.GetBonds()}
    normalized = {(i, j): kind for i, j, kind in graph(block)[1]}
    if {(min(a,b), max(a,b)) for a,b,_,_ in row['bond_table']} != set(raw_bonds):
        return False
    for a, b, kind, aromatic in row['bond_table']:
        edge = min(a,b), max(a,b)
        if aromatic or kind == 'AROMATIC':
            if normalized.get(edge) != 'AROMATIC' or raw_bonds.get(edge) not in ('SINGLE', 'DOUBLE', 'AROMATIC'):
                return False
        elif raw_bonds.get(edge) != ('SINGLE' if kind in ('UP', 'DOWN') else kind):
            return False
    return True


def positioned(mol, coords):
    if len(coords) != mol.GetNumAtoms() or any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in coords):
        raise ValueError('invalid_coordinates')
    result = Chem.Mol(mol)
    result.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(coords):
        conf.SetAtomPosition(i, point)
    result.AddConformer(conf)
    return result


def score(mol, heavy, reference, coords, checks, expected):
    full = positioned(mol, coords)
    probe = positioned(heavy, coords[:heavy.GetNumAtoms()])
    rmsd = float(rdMolAlign.GetBestRMS(probe, Chem.Mol(reference), maxMatches=100000))
    if not math.isfinite(rmsd):
        raise ValueError('nonfinite_rmsd')
    return {'rmsd_A': rmsd, 'stereo': stereo(expected, inferred(mol, coords)),
            'geometry': check_geometry(coords, checks)}, full


def evaluate(prepared, candidate):
    if 'error' in prepared or 'error' in candidate:
        return {'error': 'preparation_or_candidate: ' + prepared.get('error', candidate.get('error', 'unknown'))}
    if prepared['smiles'] != candidate['smiles']:
        return {'error': 'candidate_smiles_mismatch'}
    heavy = Chem.MolFromSmiles(prepared['smiles'])
    if heavy is None or heavy.GetNumAtoms() != prepared['reference_atoms'] or heavy.GetNumBonds() != prepared['reference_bonds']:
        return {'error': 'reference_graph_mismatch'}
    reference = positioned(heavy, prepared['reference_coordinates'])
    mol = Chem.AddHs(heavy)
    if not candidate_graph(candidate, mol):
        return {'error': 'candidate_graph_mismatch'}
    checks, expected = prepare_geometry_checks(mol), labels(mol)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
    result = {'expected_stereo': expected, 'candidate': [], 'rdkit': [],
              'candidate_reported_best_index': candidate['report']['best_index']}
    for entry in candidate['report']['entries']:
        item = {'seed': entry['seed'], 'outcome': entry['outcome'], 'energy': entry['energy']}
        if entry['coordinates'] is not None:
            measured, full = score(mol, heavy, reference, entry['coordinates'], checks, expected)
            item.update(measured)
            if props is not None:
                field = AllChem.MMFFGetMoleculeForceField(full, props, ignoreInterfragInteractions=True)
                item['external_energy'] = float(field.CalcEnergy())
        result['candidate'].append(item)
    for seed in (42, 43, 44, 45):
        item = {'seed': seed}
        copy = Chem.Mol(mol)
        params = rdDistGeom.ETKDGv4()
        params.randomSeed, params.maxIterations = seed, 5
        if rdDistGeom.EmbedMolecule(copy, params) < 0:
            item['outcome'] = 'embedding_exhausted'
        elif props is None:
            item['outcome'] = 'mmff_unavailable'
        else:
            field = AllChem.MMFFGetMoleculeForceField(copy, props, ignoreInterfragInteractions=True)
            status = field.Minimize(maxIts=500, forceTol=1e-4, energyTol=1e-6)
            energy, gradient = float(field.CalcEnergy()), field.CalcGrad()
            coords = [list(copy.GetConformer().GetAtomPosition(i)) for i in range(copy.GetNumAtoms())]
            measured, _ = score(mol, heavy, reference, coords, checks, expected)
            item.update(measured)
            clean = not item['stereo']['inverted'] and not item['stereo']['unassigned']
            eligible = status == 0 and math.isfinite(energy) and all(math.isfinite(g) and abs(g) <= 0.01 for g in gradient) and clean
            item.update({'outcome': 'converged' if eligible else 'not_eligible', 'energy': energy, 'status': status,
                         'coordinates': coords})
        result['rdkit'].append(item)
    for kind in ('candidate', 'rdkit'):
        eligible = [(i, item) for i,item in enumerate(result[kind]) if item['outcome'] == 'converged'
                    and not item['stereo']['inverted'] and not item['stereo']['unassigned']]
        best = min(eligible, key=lambda pair: (pair[1]['energy'], pair[0])) if eligible else None
        result[kind + '_best_index'] = best[0] if best else None
        result[kind + '_best_rmsd_A'] = best[1]['rmsd_A'] if best else None
        result[kind + '_oracle_rmsd_A'] = min((item['rmsd_A'] for _,item in eligible), default=None)
    result['seed_pairs'] = []
    for i in range(4):
        c, r = result['candidate'][i], result['rdkit'][i]
        if c['seed'] != r['seed']:
            raise ValueError('seed_order_mismatch')
        if (c['outcome'] != 'converged' or r['outcome'] != 'converged'
                or c['stereo']['inverted'] or c['stereo']['unassigned']):
            continue
        ccoords, rcoords = candidate['report']['entries'][i]['coordinates'], r['coordinates']
        if len(ccoords) != len(rcoords):
            raise ValueError('seed_coordinate_count_mismatch')
        maximum = max(abs(x-y) for p,q in zip(ccoords,rcoords) for x,y in zip(p,q))
        c_heavy = positioned(heavy, ccoords[:heavy.GetNumAtoms()])
        r_heavy = positioned(heavy, rcoords[:heavy.GetNumAtoms()])
        aligned = float(rdMolAlign.GetBestRMS(c_heavy, r_heavy, maxMatches=100000))
        if not math.isfinite(maximum) or not math.isfinite(aligned):
            raise ValueError('nonfinite_seed_comparison')
        result['seed_pairs'].append({'seed': c['seed'], 'max_abs_delta_A': maximum,
                                     'heavy_rmsd_A': aligned})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared', type=Path, required=True)
    parser.add_argument('--candidate', type=Path, required=True)
    parser.add_argument('--rdkit-wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
        parser.error('requires macOS arm64 RDKit 2026.09.3')
    for name, digest in LIBRARIES.items():
        if sha(Path(rdkit.__file__).parent / '.dylibs' / name) != digest:
            parser.error('reference library mismatch: ' + name)
    if sha(args.rdkit_wheel) != RDKIT_WHEEL:
        parser.error('reference wheel mismatch')
    root = Path(rdkit.__file__).parent
    extension_hashes = {}
    with zipfile.ZipFile(args.rdkit_wheel) as wheel:
        for name in EXTENSIONS:
            expected = hashlib.sha256(wheel.read('rdkit/' + name)).hexdigest()
            if sha(root / name) != expected:
                parser.error('reference extension mismatch: ' + name)
            extension_hashes[name] = expected
    prepared = [json.loads(line) for line in args.prepared.read_text().splitlines()]
    candidate = [json.loads(line) for line in args.candidate.read_text().splitlines()]
    if len(prepared) != 139 or not candidate or candidate[0]['prepared_sha256'] != sha(args.prepared):
        parser.error('incomplete or mismatched candidate input')
    meta = candidate[0]
    if (meta['script_sha256'] != sha(Path(__file__).with_name('candidate.py'))
            or meta['extension_sha256'] != CANDIDATE_EXTENSION or meta['rayon_num_threads'] != '1'
            or meta['seeds'] != [42, 43, 44, 45] or meta['max_embedding_attempts'] != 5
            or meta['max_mmff_iterations'] != 500 or meta['repair_iterations'] != 0
            or len(candidate) != meta['selected'] + 1
            or meta['selected'] != (min(meta['limit'], 138) if meta['limit'] else 138)):
        parser.error('candidate build or budget mismatch')
    if [r['member_sha256'] for r in candidate[1:]] != [r['member_sha256'] for r in prepared[1:len(candidate)]]:
        parser.error('candidate selection mismatch')
    metadata = {'kind': 'metadata', 'prepared_sha256': sha(args.prepared), 'candidate_sha256': sha(args.candidate),
                'script_sha256': sha(__file__), 'rdkit_version': rdkit.__version__, 'libraries': LIBRARIES,
                'rdkit_wheel_sha256': RDKIT_WHEEL, 'reference_extensions': extension_hashes,
                'geometry_sha256': sha(ROOT / 'scripts/benchmarks/platinum_geometry.py'),
                'stereo_sha256': sha(ROOT / 'scripts/validation/etdg_v4_sequential_differential.py'),
                'selected': meta['selected'], 'purpose': 'overlap-excluded development only'}
    RDLogger.DisableLog('rdApp.*')
    with args.output.open('w') as out:
        out.write(json.dumps(metadata, allow_nan=False) + '\n')
        out.flush()
        for number, (pre, cand) in enumerate(zip(prepared[1:], candidate[1:]), 1):
            row = {'kind': 'row', 'member_sha256': pre['member_sha256']}
            try:
                row.update(evaluate(pre, cand))
            except Exception as error:
                row['error'] = type(error).__name__ + ': ' + str(error)
            out.write(json.dumps(row, allow_nan=False, separators=(',', ':')) + '\n')
            out.flush()
            if number % 10 == 0:
                print(number, '/', meta['selected'], flush=True)


if __name__ == '__main__':
    main()
