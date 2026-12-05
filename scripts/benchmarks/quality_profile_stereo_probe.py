#!/usr/bin/env python3
"""Check quality-search conformers against RDKit-assigned atom and E/Z stereo.

Development data only: use an isolated Python environment with chematic and RDKit.
"""
import argparse
import gzip
import hashlib
import json
import os
import platform
import sys
from pathlib import Path

import chematic
import chematic.chematic as extension
from rdkit import Chem, RDLogger, rdBase
from platinum_development_probe import graph_matches, stereo_violations

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/results/prime-linux-development-100-2026-11-22.json.gz'


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--count', type=int, default=4)
    parser.add_argument('--name', help='Optional exact development-case name')
    args = parser.parse_args()
    if args.count < 1:
        parser.error('--count must be positive')
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(CORPUS, 'rt') as stream:
        inputs = json.load(stream)['results']
    rows = []
    for item in inputs:
        name = item.get('name')
        if args.name is not None and name != args.name:
            continue
        smiles = item.get('smiles', '')
        row = {'name': name, 'smiles': smiles}
        try:
            heavy = Chem.MolFromSmiles(smiles)
            if heavy is None:
                row['status'] = 'rdkit_parse_failed'
            else:
                Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)
                atom_count = sum(a.HasProp('_CIPCode') for a in heavy.GetAtoms())
                bond_count = sum(b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ) for b in heavy.GetBonds())
                row['specified_atoms'] = atom_count
                row['specified_bonds'] = bond_count
                if not atom_count and not bond_count:
                    row['status'] = 'no_rdkit_assigned_atom_or_ez_stereo'
                else:
                    reference = Chem.AddHs(heavy)
                    molecule = chematic.from_smiles(smiles).add_hydrogens()
                    if not graph_matches(molecule, reference):
                        row['status'] = 'indexed_graph_mismatch'
                    else:
                        conformers = molecule.etkdg_embed_multiple_confs_mmff_best_gradient(
                            args.count, random_seed=42, max_mmff_iters=200)
                        row['status'] = 'ok'
                        row['returned'] = len(conformers)
                        row['mmff_statuses'] = [c[0] for c in conformers]
                        row['stereo'] = stereo_violations(reference, [c[2] for c in conformers])
        except Exception as exc:
            row['status'] = 'error'
            row['error'] = f'{type(exc).__name__}: {exc}'
        rows.append(row)
    if args.name and not rows:
        parser.error('name not present in corpus')
    result = {
        'scope': 'RDKit CIP-assigned atoms and specified E/Z only; development sample',
        'corpus': str(CORPUS.relative_to(ROOT)), 'corpus_sha256': sha256(CORPUS),
        'probe_sha256': sha256(__file__), 'stereo_probe_sha256': sha256(Path(__file__).with_name('platinum_development_probe.py')),
        'python': sys.version.split()[0], 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
        'chematic_extension_sha256': sha256(extension.__file__),
        'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'),
        'requested': args.count, 'seed': 42, 'max_mmff_iters': 200, 'rows': rows,
    }
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    checked = [r for r in rows if r['status'] == 'ok']
    violations = sum(bool(v['atoms'] or v['bonds']) for r in checked for v in r['stereo'])
    print(f'{len(checked)} inputs, {sum(r["returned"] for r in checked)} conformers, {violations} with mismatched or unassigned stereo; {len(rows)-len(checked)} exclusions')


if __name__ == '__main__':
    main()
