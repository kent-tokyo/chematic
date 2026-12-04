#!/usr/bin/env python3
"""Compare single sequential-v4 conformers against exposed Platinum poses."""
import argparse
import gzip
import hashlib
import json
import math
import platform
import sys
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/benchmarks'))
from platinum_geometry import check_geometry, prepare_geometry_checks
from etdg_v4_sequential_differential import labels, inferred, stereo

ARCHIVE_HASH = '8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77'
SPLIT_HASH = 'da9b171d80e2fb4c1da8b443dcbb886660050ce4834ad2ebb4c5a9996818b16b'
EXPOSURE = ROOT / 'validation/manifests/platinum-diverse-2017-exposure.json'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_wheels(candidate, reference):
    with zipfile.ZipFile(candidate) as wheel:
        names = [n for n in wheel.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(wheel.read(names[0])).hexdigest() != sha(native.__file__):
            raise ValueError('candidate extension differs from wheel')
    root = Path(rdkit.__file__).resolve().parent
    checked = {}
    with zipfile.ZipFile(reference) as wheel:
        paths = [name for name in wheel.namelist() if name.startswith('rdkit/')
                 and (name.endswith('.so') or name.endswith('.dylib'))]
        if not paths:
            raise ValueError('reference wheel has no native binaries')
        for path in paths:
            name = path.removeprefix('rdkit/')
            value = hashlib.sha256(wheel.read(path)).hexdigest()
            if value != sha(root / name):
                raise ValueError(f'RDKit library differs from wheel: {name}')
            checked[name] = value
    return checked


def indexed_graph_equal(other, mol):
    atoms = [(a[1], a[2], a[3]) for a in other.atom_table]
    expected = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsAromatic()) for a in mol.GetAtoms()]
    bonds = sorted((min(a, b), max(a, b), order) for a, b, order, _ in other.bond_table)
    reference = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                        max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()).upper())
                       for b in mol.GetBonds())
    return atoms == expected and bonds == reference


def score(mol, heavy_graph, ref, coords, checks, expected):
    if len(coords) != mol.GetNumAtoms() or not all(math.isfinite(v) for xyz in coords for v in xyz):
        raise ValueError('invalid coordinate count or non-finite coordinate')
    probe = Chem.Mol(heavy_graph)
    probe.RemoveAllConformers()
    conformer = Chem.Conformer(heavy_graph.GetNumAtoms())
    conformer.Set3D(True)
    for i, point in enumerate(coords[:heavy_graph.GetNumAtoms()]):
        conformer.SetAtomPosition(i, tuple(point))
    probe.AddConformer(conformer)
    rmsd = rdMolAlign.GetBestRMS(probe, ref, maxMatches=100000)
    if not math.isfinite(rmsd):
        raise ValueError('non-finite RMSD')
    return {'rmsd_A': rmsd, 'stereo': stereo(expected, inferred(mol, coords)),
            'geometry': check_geometry(coords, checks)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True)
    p.add_argument('--split', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--include-checked', action='store_true', help='also run the checked retry API')
    p.add_argument('--include-relaxed-ring-nitrogen', action='store_true', help='also run the experimental relaxed bounds API')
    args = p.parse_args()
    if sha(args.archive) != ARCHIVE_HASH or sha(args.split) != SPLIT_HASH:
        p.error('archive or split differs from the pinned development inputs')
    checked = check_wheels(args.candidate_wheel, args.rdkit_wheel)
    selection = {r['index']: r for r in json.loads(args.split.read_text())['rows']
                 if r.get('split') == 'development'}
    if len(selection) != 404:
        raise ValueError('development selection is not 404 rows')
    output = {'platform': platform.platform(), 'python': sys.version, 'rdkit': rdBase.rdkitVersion,
              'candidate_wheel_sha256': sha(args.candidate_wheel), 'extension_sha256': sha(native.__file__),
              'rdkit_wheel_sha256': sha(args.rdkit_wheel), 'checked_rdkit_files': checked,
              'archive_sha256': sha(args.archive), 'split_sha256': sha(args.split),
              'exposure_sha256': sha(EXPOSURE),
              'script_sha256': sha(__file__),
              'geometry_script_sha256': sha(ROOT / 'scripts/benchmarks/platinum_geometry.py'),
              'stereo_script_sha256': sha(ROOT / 'scripts/validation/etdg_v4_sequential_differential.py'),
              'seed': 42, 'max_seeds': 2, 'include_checked': args.include_checked,
              'include_relaxed_ring_nitrogen': args.include_relaxed_ring_nitrogen, 'rows': []}
    RDLogger.DisableLog('rdApp.*')
    exposure = json.loads(EXPOSURE.read_text())['molecules']
    with gzip.open(args.archive, 'rb') as stream:
        for index, reference in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index not in selection:
                continue
            entry = selection[index]
            row = {'index': index, 'name': entry['name']}
            try:
                if reference is None or reference.GetProp('_Name') != entry['name']:
                    raise ValueError('source name or record index mismatch')
                if reference.GetNumConformers() != 1 or not reference.GetConformer().Is3D():
                    raise ValueError('reference does not have one 3D conformer')
                graph = Chem.MolFromSmiles(Chem.MolToSmiles(reference, isomericSmiles=True))
                if graph is None or len(Chem.GetMolFrags(graph)) != 1:
                    raise ValueError('invalid or multifragment graph')
                smiles = Chem.MolToSmiles(graph, isomericSmiles=True)
                if index >= len(exposure) or smiles != exposure[index]['smiles']:
                    raise ValueError('canonical graph differs from indexed exposure manifest')
                graph = Chem.MolFromSmiles(smiles)
                if graph is None:
                    raise ValueError('canonical SMILES cannot be reparsed')
                if any(a.GetIsotope() for a in graph.GetAtoms()):
                    raise ValueError('isotope graph identity is not checked by this probe')
                if any(a.GetAtomicNum() == 1 for a in graph.GetAtoms()):
                    raise ValueError('SMILES graph contains explicit hydrogen atoms')
                mapping = reference.GetSubstructMatch(graph, useChirality=True)
                if len(mapping) != graph.GetNumAtoms() or len(mapping) != reference.GetNumHeavyAtoms():
                    raise ValueError('heavy reference atom mapping is incomplete')
                ref_conf = reference.GetConformer()
                ref_graph = Chem.Mol(graph)
                mapped_conf = Chem.Conformer(graph.GetNumAtoms())
                mapped_conf.Set3D(True)
                for i, source_index in enumerate(mapping):
                    mapped_conf.SetAtomPosition(i, ref_conf.GetAtomPosition(source_index))
                ref_graph.AddConformer(mapped_conf)
                reference = ref_graph
                if rdMolAlign.GetBestRMS(Chem.Mol(reference), reference, maxMatches=100000) > 1e-6:
                    raise ValueError('reference self-alignment failed')
                other = chematic.from_smiles(smiles)
                native_graph = Chem.MolFromSmiles(other.rdkit_smiles)
                if native_graph is None or Chem.MolToSmiles(native_graph, isomericSmiles=True) != smiles:
                    raise ValueError('stereochemical graph identity mismatch')
                other = other.add_hydrogens()
                mol = Chem.AddHs(graph)
                if not indexed_graph_equal(other, mol):
                    raise ValueError('indexed atom, charge, aromaticity or bond mismatch')
                checks = prepare_geometry_checks(mol)
                expected = labels(mol)
                row.update(smiles=smiles, expected_stereo=expected,
                           geometry_coverage={'bonds': len(checks[0]), 'bond_total': mol.GetNumBonds(),
                                              'angles': len(checks[1]),
                                              'angle_total': sum(a.GetDegree() * (a.GetDegree()-1)//2 for a in mol.GetAtoms())})
                first_coords = None
                arms = ('rdkit', 'corrected', 'retry') + (('checked',) if args.include_checked else ()) + (('relaxed_ring_nitrogen',) if args.include_relaxed_ring_nitrogen else ())
                for arm in arms:
                    try:
                        if arm == 'rdkit':
                            candidate = Chem.Mol(mol)
                            params = AllChem.ETKDGv3()
                            params.ETversion, params.randomSeed, params.numThreads = 4, 42, 1
                            params.useLegacyImplementation = True
                            if AllChem.EmbedMolecule(candidate, params) != 0:
                                raise RuntimeError('embedding failed')
                            coords = candidate.GetConformer().GetPositions().tolist()
                            metadata = {'seed': 42, 'attempts': 1}
                        elif arm == 'corrected':
                            coords = other.etkdg_embed_corrected(random_seed=42, et_version=4)
                            metadata = {'seed': 42, 'attempts': 1}
                        elif arm == 'retry':
                            result = other.etkdg_embed_corrected_retry(random_seed=42, et_version=4, max_seeds=2)
                            if result is None:
                                raise RuntimeError('seed budget exhausted')
                            coords = result['coords']
                            metadata = {'seed': result['seed'], 'attempts': result['attempts']}
                        elif arm == 'relaxed_ring_nitrogen':
                            coords = other.etkdg_embed_corrected_relaxed_ring_nitrogen(random_seed=42, et_version=4)
                            metadata = {'seed': 42, 'attempts': 1}
                        else:
                            result = other.etkdg_embed_corrected_checked(random_seed=42, et_version=4, max_seeds=2)
                            metadata = {k: result[k] for k in ('seed', 'attempts', 'embedding_failures',
                                        'geometry_rejections', 'stereo_rejections', 'unevaluable_stereo')}
                            if result['coords'] is None:
                                row[arm] = {'status': 'exhausted', **metadata}
                                continue
                            coords = result['coords']
                        if arm == 'corrected':
                            first_coords = coords
                        if arm == 'retry' and metadata['attempts'] == 1 and coords != first_coords:
                            raise ValueError('first-seed retry coordinates differ from single call')
                        if arm == 'relaxed_ring_nitrogen':
                            metadata['matches_corrected_coordinates'] = coords == first_coords
                        row[arm] = {'status': 'ok', **metadata, **score(mol, graph, reference, coords, checks, expected)}
                    except Exception as error:
                        row[arm] = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
            except Exception as error:
                row['input_error'] = f'{type(error).__name__}: {error}'
            output['rows'].append(row)
    if len(output['rows']) != 404:
        raise ValueError('archive missing development rows')
    if all('input_error' in row for row in output['rows']):
        raise ValueError('no development inputs passed identity checks')
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    arms = ('rdkit', 'corrected', 'retry') + (('checked',) if args.include_checked else ()) + (('relaxed_ring_nitrogen',) if args.include_relaxed_ring_nitrogen else ())
    print('records', len(output['rows']), 'input errors', sum('input_error' in r for r in output['rows']),
          'engine failures', {arm: sum(r.get(arm, {}).get('status') != 'ok' for r in output['rows'])
                              for arm in arms})


if __name__ == '__main__':
    main()
