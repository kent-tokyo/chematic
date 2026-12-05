#!/usr/bin/env python3
"""Compare restricted sequential ETversion 4 embeddings with RDKit 2026.09.3."""
import argparse
import hashlib
import json
import platform
import random
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def labels(molecule):
    mol = Chem.Mol(molecule)
    for obj in list(mol.GetAtoms()) + list(mol.GetBonds()):
        if obj.HasProp('_CIPCode'):
            obj.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(mol)
    out = {f'a:{a.GetIdx()}': a.GetProp('_CIPCode') for a in mol.GetAtoms()
           if a.HasProp('_CIPCode')}
    for b in mol.GetBonds():
        if b.HasProp('_CIPCode'):
            i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            out[f'b:{i}:{j}'] = b.GetProp('_CIPCode')
    return out


def inferred(template, coordinates):
    mol = Chem.Mol(template)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coordinates):
        conf.SetAtomPosition(i, tuple(float(v) for v in xyz))
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    return labels(mol)


def stereo(expected, actual):
    return {'matched': sum(actual.get(k) == v for k, v in expected.items()),
            'inverted': [k for k, v in expected.items() if k in actual and actual[k] != v],
            'unassigned': [k for k in expected if k not in actual]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--probe', type=Path, required=True)
    p.add_argument('--probe-python', type=Path, help='run the probe as a Python script')
    p.add_argument('--candidate-wheel', type=Path, help='record the candidate wheel hash')
    p.add_argument('--rdkit-wheel', type=Path, required=True, help='reference wheel to verify')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--sample', type=int, default=500)
    p.add_argument('--sample-seed', type=int, default=7)
    p.add_argument('--embed-seed', type=int, default=42)
    p.add_argument('--small', action='store_true', help='enable small-ring torsion patterns')
    p.add_argument('--no-macro', action='store_true', help='disable macrocycle torsion patterns')
    p.add_argument('--basic', action='store_true', help='enable basic structural knowledge')
    p.add_argument('--no-experimental', action='store_true', help='disable experimental torsions')
    p.add_argument('--corrected-probe', action='store_true', help='request the corrected probe path')
    p.add_argument('--retry-corrected', action='store_true', help='try two corrected seeds via Python')
    p.add_argument('--exclude-seed', type=int)
    p.add_argument('--max-atoms', type=int, default=256)
    args = p.parse_args()
    if bool(args.probe_python) != bool(args.candidate_wheel):
        p.error('--probe-python and --candidate-wheel must be supplied together')
    if args.retry_corrected and (not args.probe_python or not args.corrected_probe):
        p.error('--retry-corrected requires --corrected-probe and a Python wheel probe')
    rdkit_root = Path(rdkit.__file__).resolve().parent
    checked_rdkit = {}
    with zipfile.ZipFile(args.rdkit_wheel) as wheel:
        for path in ('Chem/rdchem.so', 'Chem/rdDistGeom.so',
                     '.dylibs/libRDKitForceFieldHelpers.1.dylib',
                     '.dylibs/libRDKitDistGeomHelpers.1.dylib'):
            expected = hashlib.sha256(wheel.read('rdkit/' + path)).hexdigest()
            if digest(rdkit_root / path) != expected:
                raise ValueError(f'loaded RDKit installation differs from reference wheel: {path}')
            checked_rdkit[path] = expected
    expected_extension_hash = None
    if args.candidate_wheel:
        with zipfile.ZipFile(args.candidate_wheel) as wheel:
            extensions = [n for n in wheel.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
            if len(extensions) != 1:
                raise ValueError('candidate wheel must contain exactly one chematic extension')
            expected_extension_hash = hashlib.sha256(wheel.read(extensions[0])).hexdigest()
    RDLogger.DisableLog('rdApp.*')
    corpus = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    if args.exclude_seed is not None:
        excluded = set(random.Random(args.exclude_seed).sample(corpus, args.sample))
        corpus = [line for line in corpus if line not in excluded]
    sample = random.Random(args.sample_seed).sample(corpus, args.sample)
    result = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
              'rdkit_module': Chem.__file__, 'probe_sha256': digest(args.probe),
              'rdkit_wheel_sha256': digest(args.rdkit_wheel), 'checked_rdkit_files': checked_rdkit,
              'corpus_sha256': digest(CORPUS), 'script_sha256': digest(Path(__file__)),
              'sample_seed': args.sample_seed, 'exclude_seed': args.exclude_seed,
              'candidate_wheel_sha256': digest(args.candidate_wheel) if args.candidate_wheel else None,
              'embed_seed': args.embed_seed, 'sample': args.sample, 'max_atoms': args.max_atoms,
              'small': args.small, 'macro': not args.no_macro,
              'basic': args.basic, 'experimental': not args.no_experimental,
              'corrected_probe': args.corrected_probe,
              'retry_corrected': args.retry_corrected,
              'rows': [], 'excluded': []}
    command = ([str(args.probe_python), str(args.probe)] if args.probe_python else [str(args.probe)])
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, bufsize=1) as process:
        for index, smiles in enumerate(sample):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or len(Chem.GetMolFrags(mol)) != 1:
                result['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'parse_or_fragments'})
                continue
            mol = Chem.AddHs(mol)
            if mol.GetNumAtoms() > args.max_atoms:
                result['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'max_atoms'})
                continue
            process.stdin.write(json.dumps({'smiles': smiles, 'seed': args.embed_seed,
                                            'small': args.small, 'macro': not args.no_macro,
                                            'basic': args.basic, 'exp': not args.no_experimental,
                                            'corrected': args.corrected_probe,
                                            'retry': args.retry_corrected}) + '\n')
            process.stdin.flush()
            response = process.stdout.readline()
            if not response:
                raise RuntimeError(f'probe exited at input {index}')
            trial = json.loads(response)
            if expected_extension_hash is not None:
                provenance = trial.get('provenance', {})
                if provenance.get('extension_sha256') != expected_extension_hash:
                    raise ValueError('probe loaded an extension different from the candidate wheel')
                if 'candidate_provenance' not in result:
                    result['candidate_provenance'] = provenance
                elif result['candidate_provenance'] != provenance:
                    raise ValueError('candidate provenance changed during run')
            row = {'index': index, 'smiles': smiles}
            if args.retry_corrected and 'error' not in trial:
                row['actual_seed'] = trial['actual_seed']
                row['attempts'] = trial['attempts']
            expected = labels(mol)
            row['expected_stereo'] = expected
            params = AllChem.ETKDGv3()
            params.randomSeed = args.embed_seed
            params.ETversion = 4
            params.useBasicKnowledge = args.basic
            params.useExpTorsionAnglePrefs = not args.no_experimental
            params.useLegacyImplementation = True
            params.useSmallRingTorsions = args.small
            params.useMacrocycleTorsions = not args.no_macro
            code = AllChem.EmbedMolecule(mol, params)
            if code != 0:
                row['rdkit_error'] = 'embedding failed'
            else:
                reference = np.asarray(mol.GetConformer().GetPositions())
                row['rdkit_stereo'] = stereo(expected, inferred(mol, reference))
            if 'error' in trial:
                row['chematic_error'] = trial['error']
            else:
                try:
                    if trial['atom_numbers'] != [a.GetAtomicNum() for a in mol.GetAtoms()]:
                        raise ValueError('atom identities differ')
                    edges = [[min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                              max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in mol.GetBonds()]
                    if sorted(trial['bonds']) != sorted(edges):
                        raise ValueError('indexed connectivity differs')
                    coords = np.asarray(trial['coords'])
                    if coords.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(coords).all():
                        raise ValueError('invalid coordinates')
                    row['chematic_stereo'] = stereo(expected, inferred(mol, coords))
                    if code == 0:
                        row['max_unaligned_delta_A'] = float(np.max(np.abs(coords - reference)))
                        heavy = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()])
                        a, b = coords[heavy], reference[heavy]
                        a, b = a-a.mean(axis=0), b-b.mean(axis=0)
                        u, _, vt = np.linalg.svd(a.T @ b)
                        correction = np.diag([1., 1., -1. if np.linalg.det(u @ vt) < 0 else 1.])
                        row['rmsd_heavy_fixed_A'] = float(np.sqrt(np.mean(np.sum((a @ u @ correction @ vt - b)**2, axis=1))))
                except Exception as exc:
                    row['comparison_error'] = f'{type(exc).__name__}: {exc}'
            result['rows'].append(row)
        process.stdin.close()
        if process.wait() != 0:
            raise RuntimeError('probe exited unsuccessfully')
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    print(len(result['rows']), 'processed,', len(result['excluded']), 'excluded,',
          sum('rdkit_error' in r for r in result['rows']), 'RDKit failures,',
          sum('chematic_error' in r for r in result['rows']), 'chematic failures,',
          sum('comparison_error' in r for r in result['rows']), 'comparison errors')


if __name__ == '__main__':
    main()
