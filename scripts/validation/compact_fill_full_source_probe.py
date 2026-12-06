#!/usr/bin/env python3
"""Run source compact fill on all 300 exposed PDB inputs, without a deadline."""
import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdMolAlign

spec = importlib.util.spec_from_file_location('geometry_probe', 'scripts/validation/compact_fill_geometry_probe.py')
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)
SDF = Path('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf')
SIM = Path('benchmarks/2026-12-07-compact-fill-exposed/simulation.jsonl.gz')
EXPECTED_CHEMATIC = '831b2d14c7b8ab1a58fa235291a476a31cc598593f268c044c8853b485dc0c00'
EXPECTED_RDKIT = '94a639de8f7ef752db930971e6b5eb1f096dead39a339194d0f717dfd48a4664'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pairwise_screen(heavy, conformers, primary_count):
    mol = Chem.Mol(heavy)
    for entry in conformers:
        c = Chem.Conformer(mol.GetNumAtoms())
        for i, point in enumerate(entry['coordinates'][:mol.GetNumAtoms()]):
            c.SetAtomPosition(i, point)
        mol.AddConformer(c, assignId=True)
    violations = []
    for i in range(len(conformers)):
        for j in range(i):
            threshold = 1.0 if i < primary_count else 0.5
            rms = rdMolAlign.GetBestAlignmentTransform(
                mol, mol, prbCid=i, refCid=j, maxMatches=1000,
                symmetrizeConjugatedTerminalGroups=True)[0]
            if rms < threshold - 1e-7:
                violations.append({'i': i, 'j': j, 'rms': rms, 'threshold': threshold})
    return violations


def run(ref, original):
    smiles = ref.GetProp('smiles')
    row = {'name': ref.GetProp('_Name'), 'smiles': smiles, 'simulation_outcome': original['outcome']}
    stage = 'graph'
    try:
        heavy = Chem.MolFromSmiles(smiles)
        rdkit = Chem.AddHs(heavy)
        candidate = chematic.from_smiles(smiles).add_hydrogens()
        prefix = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in heavy.GetAtoms()]
        actual = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rdkit.GetAtoms()][:len(prefix)]
        if prefix != actual or not geometry.verify_indexed_graph(candidate, rdkit):
            raise ValueError('indexed graph, isotope or hydrogen-prefix mismatch')
        stage = 'fill'
        filled = candidate.compact_conformer_ensemble_with_fill(
            10, candidates=50, rms_threshold=1.0, fill_rms_threshold=0.5,
            random_seed=42, max_iters=500)
        stage = 'score_and_screen'
        scored = geometry.evaluate(ref, heavy, filled)
        violations = pairwise_screen(heavy, filled['conformers'], filled['primary_count'])
        row.update({'outcome': 'ok', 'force_field': filled['force_field'], 'embedded': filled['embedded'],
                    'primary_count': filled['primary_count'], 'conformers': scored,
                    'pairwise_rms_violations': violations})
        if original['outcome'] == 'ok':
            expected_ids = [original['candidate_indices'][i] for i in original['fill_indices']]
            expected_scores = [original['scores'][str(i)] for i in original['fill_indices']]
            actual_ids = [c['candidate_index'] for c in scored]
            same_ids = expected_ids == actual_ids
            max_difference = (max((abs(a - b['crystal_rms']) for a, b in zip(expected_scores, scored)),
                                  default=0.0) if len(expected_scores) == len(scored) else None)
            row['simulation_comparison'] = {'same_indices': same_ids, 'max_score_difference': max_difference,
                'same_primary_count': filled['primary_count'] == len(original['primary_indices'])}
    except Exception as exc:
        message = str(exc)
        unsupported = stage == 'fill' and 'MMFF94 unavailable' in message and 'UFF is missing parameters' in message
        row.update({'outcome': 'force_field_unsupported' if unsupported else 'error', 'stage': stage,
                    'error': f'{type(exc).__name__}: {message}'})
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if any(os.environ.get(k) != '1' for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')):
        parser.error('set RAYON_NUM_THREADS, OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1')
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    if sha(extension) != EXPECTED_CHEMATIC or sha(rdBase.__file__) != EXPECTED_RDKIT:
        parser.error('loaded binaries differ from the pinned source and RDKit wheels')
    RDLogger.DisableLog('rdApp.*')
    refs = list(Chem.SDMolSupplier(str(SDF)))
    with gzip.open(SIM, 'rt') as stream:
        sim = [json.loads(line) for line in stream]
    rows = sim[1:]
    by_name = {row['name']: row for row in rows}
    if len(refs) != 300 or any(ref is None for ref in refs) or len(rows) != 300 or len(by_name) != 300 or {
        ref.GetProp('_Name') for ref in refs
    } != set(by_name):
        parser.error('reference and simulation rows do not match exactly')
    meta = {'record': 'metadata', 'input_count': 300, 'seed': 42, 'candidates': 50,
            'primary_threshold': 1.0, 'fill_threshold': 0.5, 'max_iters': 500, 'max_conformers': 10,
            'sdf_sha256': sha(SDF), 'simulation_sha256': sha(SIM), 'script_sha256': sha(__file__),
            'geometry_probe_sha256': sha(geometry.__file__),
            'stereo_verifier_sha256': sha(geometry.platinum_stereo_strict.__file__), 'extension_sha256': sha(extension),
            'rdkit_extension_sha256': sha(rdBase.__file__), 'python': sys.version, 'platform': platform.platform(),
            'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')}}
    with args.output.open('x') as stream:
        stream.write(json.dumps(meta, allow_nan=False) + '\n')
        stream.flush()
        for index, ref in enumerate(refs):
            result = run(ref, by_name[ref.GetProp('_Name')])
            stream.write(json.dumps({'record': 'row', **result}, allow_nan=False) + '\n')
            stream.flush()
            if (index + 1) % 25 == 0 or result['outcome'] != 'ok':
                print(f'{index + 1}/300 {result["name"]} {result["outcome"]}', flush=True)


if __name__ == '__main__':
    main()
