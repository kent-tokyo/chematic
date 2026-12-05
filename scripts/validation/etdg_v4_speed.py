#!/usr/bin/env python3
"""Paired single-thread sequential Gaussian ETDG timing on 36 parsed molecules."""
import argparse
import gzip
import hashlib
import json
import platform
import statistics
import time
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / 'benchmarks/2026-12-05-etdg-v4-sequential/original.json.gz'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-wheel', type=Path, required=True)
    parser.add_argument('--rdkit-wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with zipfile.ZipFile(args.candidate_wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(wheel.read(names[0])).hexdigest() != sha(native.__file__):
            raise ValueError('candidate extension differs from wheel')
    root = Path(rdkit.__file__).resolve().parent
    with zipfile.ZipFile(args.rdkit_wheel) as wheel:
        for name in ('Chem/rdchem.so', 'Chem/rdDistGeom.so', '.dylibs/libRDKitForceFieldHelpers.1.dylib', '.dylibs/libRDKitDistGeomHelpers.1.dylib'):
            if hashlib.sha256(wheel.read('rdkit/' + name)).hexdigest() != sha(root / name):
                raise ValueError(f'RDKit reference differs from wheel: {name}')
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(INPUT, 'rt') as f:
        source = json.load(f)
    prepared = []
    for row in source['rows']:
        if 'max_unaligned_delta_A' not in row:
            continue
        r = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
        if r.GetNumAtoms() > 60:
            continue
        m = chematic.from_smiles(row['smiles']).add_hydrogens()
        if [a[1] for a in m.atom_table] != [a.GetAtomicNum() for a in r.GetAtoms()]:
            raise ValueError('atom identities differ')
        edges = sorted(tuple(sorted((b[0], b[1]))) for b in m.bond_table)
        ref_edges = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in r.GetBonds())
        if edges != ref_edges:
            raise ValueError('connectivity differs')
        prepared.append((row['index'], row['smiles'], m, r, r.GetNumAtoms()))
        if len(prepared) == 36:
            break
    if len(prepared) != 36:
        raise ValueError('not enough inputs')
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.ETversion = 4
    params.useBasicKnowledge = False
    params.useLegacyImplementation = True
    params.numThreads = 1

    def run(arm):
        start = time.perf_counter()
        for index, _, mol, reference, atom_count in prepared:
            if arm == 'rdkit':
                if AllChem.EmbedMolecule(reference, params) != 0:
                    raise RuntimeError(f'RDKit failed index {index}')
            else:
                xyz = mol.rdkit_embed(random_seed=42, et_version=4, use_basic_knowledge=False)
                if len(xyz) != atom_count:
                    raise ValueError(f'coordinate count mismatch index {index}')
        return time.perf_counter() - start

    run('rdkit')
    run('chematic')
    times = {'rdkit': [], 'chematic': []}
    for iteration in range(5):
        for arm in (('rdkit', 'chematic') if iteration % 2 == 0 else ('chematic', 'rdkit')):
            times[arm].append(run(arm))
    output = {'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion, 'chematic': chematic.__version__,
              'candidate_wheel_sha256': sha(args.candidate_wheel), 'rdkit_wheel_sha256': sha(args.rdkit_wheel),
              'candidate_extension_sha256': sha(native.__file__), 'source_sha256': sha(INPUT),
              'script_sha256': sha(Path(__file__)), 'seed': 42, 'max_atoms': 60,
              'cases': [{'index': i, 'smiles': s} for i, s, _, _, _ in prepared],
              'seconds': times, 'median_seconds': {k: statistics.median(v) for k, v in times.items()}}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    print(output['median_seconds'])


if __name__ == '__main__':
    main()
