#!/usr/bin/env python3
"""Record seeded embedding hashes and declared-stereo diagnostics on two samples."""
import argparse
import hashlib
import json
import platform
import random
import struct
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    original = random.Random(7).sample(lines, 500)
    original_smiles = set(original)
    remaining = [line for line in lines if line not in original_smiles]
    followup = random.Random(19).sample(remaining, 500)
    rows = []
    for sample, smiles_list in [('original', original), ('followup', followup)]:
        for index, smiles in enumerate(smiles_list):
            row = {'sample': sample, 'index': index, 'smiles': smiles}
            try:
                reference = Chem.MolFromSmiles(smiles)
                if reference is None or len(Chem.GetMolFrags(reference)) != 1:
                    row['status'] = 'excluded_fragments_or_parse'
                else:
                    reference = Chem.AddHs(reference)
                    params = AllChem.ETKDGv3()
                    params.randomSeed = 42
                    if AllChem.EmbedMolecule(reference, params) != 0:
                        row['status'] = 'excluded_rdkit_embed'
                    else:
                        mol = chematic.from_smiles(smiles).add_hydrogens()
                        if [a[1] for a in mol.atom_table] != [a.GetAtomicNum() for a in reference.GetAtoms()]:
                            raise ValueError('atom identity mismatch')
                        edges = sorted(tuple(sorted((b[0], b[1]))) for b in mol.bond_table)
                        reference_edges = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                                                 for b in reference.GetBonds())
                        if edges != reference_edges:
                            raise ValueError('connectivity mismatch')
                        coords = mol.rdkit_embed(random_seed=42)
                        digest = hashlib.sha256(b''.join(struct.pack('<d', x) for point in coords for x in point)).hexdigest()
                        report = mol.stereo_3d_diagnostics(coords)
                        row.update(status='ok', coordinate_sha256=digest, report=report)
            except Exception as exc:
                row.update(status='error', error=f'{type(exc).__name__}: {exc}')
            rows.append(row)
    output = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'python': platform.python_version(), 'platform': platform.platform(),
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    for sample in ('original', 'followup'):
        subset = [r for r in rows if r['sample'] == sample]
        print(sample, 'ok', sum(r['status'] == 'ok' for r in subset),
              'excluded', sum(r['status'].startswith('excluded') for r in subset),
              'errors', sum(r['status'] == 'error' for r in subset))


if __name__ == '__main__':
    main()
