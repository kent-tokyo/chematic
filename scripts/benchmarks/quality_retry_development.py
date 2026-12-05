#!/usr/bin/env python3
"""Compare quality-profile retry with its zero-budget output on Prime development cases."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import chematic
import chematic.chematic as extension
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from platinum_development_probe import graph_matches, stereo_violations

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/results/prime-linux-development-100-2026-11-22.json.gz'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()



def independent_score(mol, coords):
    probe = Chem.Mol(mol)
    probe.RemoveAllConformers()
    conformer = Chem.Conformer(probe.GetNumAtoms())
    for i, xyz in enumerate(coords):
        conformer.SetAtomPosition(i, xyz)
    probe.AddConformer(conformer)
    properties = AllChem.MMFFGetMoleculeProperties(probe, mmffVariant='MMFF94')
    if properties is None:
        raise ValueError('RDKit MMFF parameterization failed')
    field = AllChem.MMFFGetMoleculeForceField(probe, properties, nonBondedThresh=100.0,
                                              ignoreInterfragInteractions=True)
    if field is None:
        raise ValueError('RDKit MMFF field creation failed')
    return {'energy': field.CalcEnergy(), 'max_abs_gradient': max(map(abs, field.CalcGrad()), default=0.0)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(CORPUS, 'rt') as stream:
        items = json.load(stream)['results']
    rows = []
    for item in items:
        smiles = item.get('smiles', '')
        row = {'name': item.get('name'), 'smiles': smiles}
        try:
            heavy = Chem.MolFromSmiles(smiles)
            if heavy is None:
                row['status'] = 'parse_failed'
            else:
                Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)
                atoms = sum(a.HasProp('_CIPCode') for a in heavy.GetAtoms())
                bonds = sum(b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ) for b in heavy.GetBonds())
                if not atoms and not bonds:
                    row['status'] = 'no_rdkit_assigned_atom_or_ez_stereo'
                else:
                    reference = Chem.AddHs(heavy)
                    mol = chematic.from_smiles(smiles).add_hydrogens()
                    if not graph_matches(mol, reference):
                        row['status'] = 'indexed_graph_mismatch'
                    else:
                        start = time.perf_counter()
                        before = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, random_seed=42, max_mmff_iters=200)
                        before_seconds = time.perf_counter() - start
                        start = time.perf_counter()
                        after = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, random_seed=42, max_mmff_iters=200, retry_max_iters=400, retry_candidates=4)
                        after_seconds = time.perf_counter() - start
                        if len(before) != len(after):
                            raise ValueError('returned count changed')
                        old_stereo = stereo_violations(reference, [x[2] for x in before])
                        new_stereo = stereo_violations(reference, [x[2] for x in after])
                        row.update(status='ok', before_seconds=before_seconds, after_seconds=after_seconds,
                                   specified_atoms=atoms, specified_bonds=bonds, conformers=[])
                        for old, new, old_st, new_st in zip(before, after, old_stereo, new_stereo):
                            row['conformers'].append({
                                'before_status': old[0], 'after_status': new[0],
                                'before_energy': old[1], 'after_energy': new[1],
                                'before_rescored': mol.rdkit_mmff_energy(old[2]),
                                'after_rescored': mol.rdkit_mmff_energy(new[2]),
                                'before_rdkit': independent_score(reference, old[2]),
                                'after_rdkit': independent_score(reference, new[2]),
                                'changed': old[2] != new[2],
                                'before_stereo': old_st, 'after_stereo': new_st,
                            })
        except Exception as exc:
            row['status'] = 'error'
            row['error'] = f'{type(exc).__name__}: {exc}'
        rows.append(row)
    result = {'scope': 'Prime development cases with RDKit-assigned tetrahedral CIP or E/Z only',
              'corpus_sha256': digest(CORPUS), 'script_sha256': digest(__file__),
              'stereo_script_sha256': digest(Path(__file__).with_name('platinum_development_probe.py')),
              'extension_sha256': digest(extension.__file__), 'rdkit': rdBase.rdkitVersion,
              'python': sys.version.split()[0], 'platform': platform.platform(),
              'rayon_num_threads': os.getenv('RAYON_NUM_THREADS'), 'requested_confs': 4,
              'seed': 42, 'initial_iters': 200, 'retry_iters': 400, 'retry_candidates': 4,
              'rows': rows}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    ok = [r for r in rows if r['status'] == 'ok']
    cases = [c for r in ok for c in r['conformers']]
    print(f'{len(ok)} inputs, {len(cases)} conformers, '
          f'converged {sum(c["before_status"] == 0 for c in cases)} -> '
          f'{sum(c["after_status"] == 0 for c in cases)}, '
          f'changed {sum(c["changed"] for c in cases)}; '
          f'{len(rows)-len(ok)} exclusions/errors')


if __name__ == '__main__':
    main()
