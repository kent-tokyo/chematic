#!/usr/bin/env python3
"""Recheck the stereo-labeled plain-ETDG sample across five additional seeds."""
import argparse
import gzip
import json
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

import plain_etdg_wheel_differential as oracle

# Keep direct execution independent of the current directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.lib.evidence_io import sha256_file as digest

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'benchmarks/2026-12-05-plain-etdg'
SEEDS = (1, 7, 19, 99, 2026)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    inputs = [DATA / 'original.json.gz', DATA / 'followup.json.gz']
    for path in inputs:
        with gzip.open(path, 'rt') as source:
            cases = json.load(source)['cases']
        for case in cases:
            if not case['expected_stereo']:
                continue
            smiles = case['smiles']
            reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
            expected = oracle.labels(reference)
            if expected != case['expected_stereo']:
                raise ValueError(f'{path.name} index {case["index"]}: stereo labels differ')
            molecule = chematic.from_smiles(smiles).add_hydrogens()
            if [a[1] for a in molecule.atom_table] != [a.GetAtomicNum() for a in reference.GetAtoms()]:
                raise ValueError(f'{path.name} index {case["index"]}: atom identities differ')
            edges = sorted(tuple(sorted((b[0], b[1]))) for b in molecule.bond_table)
            expected_edges = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                                    for b in reference.GetBonds())
            if edges != expected_edges:
                raise ValueError(f'{path.name} index {case["index"]}: connectivity differs')
            for seed in SEEDS:
                row = {'sample': path.name, 'index': case['index'], 'smiles': smiles,
                       'seed': seed, 'expected': expected}
                trial = Chem.Mol(reference)
                params = AllChem.ETKDGv3()
                params.randomSeed = seed
                params.useBasicKnowledge = False
                if AllChem.EmbedMolecule(trial, params) != 0:
                    row['rdkit_error'] = 'embedding failed'
                else:
                    row['rdkit'] = oracle.stereo(expected, oracle.inferred(
                        reference, trial.GetConformer().GetPositions()))
                try:
                    coords = molecule.rdkit_embed(random_seed=seed, use_basic_knowledge=False)
                    row['chematic'] = oracle.stereo(expected, oracle.inferred(reference, coords))
                except Exception as exc:
                    row['chematic_error'] = f'{type(exc).__name__}: {exc}'
                rows.append(row)
    out = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
           'chematic': chematic.__version__, 'rdkit_module': Chem.__file__,
           'chematic_module': chematic.__file__, 'seeds': SEEDS,
           'input_sha256': {p.name: digest(p) for p in inputs},
           'oracle_script_sha256': digest(Path(oracle.__file__)),
           'script_sha256': digest(Path(__file__)), 'rows': rows}
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
    print(f'{len(rows)} attempts across {len(rows) // len(SEEDS)} selected molecules')


if __name__ == '__main__':
    main()
