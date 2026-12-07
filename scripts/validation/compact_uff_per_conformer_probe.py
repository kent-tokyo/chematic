#!/usr/bin/env python3
"""Compare compact UFF candidates with same-coordinate individual fields."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

SOURCES = ['FP(F)(F)(F)F', 'C[PH](F)(Cl)Br']

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for smiles in SOURCES:
        m = chematic.from_smiles(smiles).add_hydrogens()
        rd = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if [a[1] for a in m.atom_table] != [a.GetAtomicNum() for a in rd.GetAtoms()]:
            raise ValueError('atom mapping differs')
        cb = sorted((min(a,b), max(a,b), order) for a,b,order,_ in m.bond_table)
        rb = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                     max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                    for b in rd.GetBonds())
        if cb != rb:
            raise ValueError('bond mapping differs')
        candidates = m.rdkit_embed_multiple_confs(8, random_seed=42)
        ensemble = m.compact_conformer_ensemble(8, candidates=8, random_seed=42,
                                                rms_threshold=0.0, max_iters=50)
        if ensemble['force_field'] != 'UFF' or len(candidates) != 8 or len(ensemble['conformers']) != 8:
            raise ValueError('unexpected force field or candidate count')
        for conf in ensemble['conformers']:
            index = conf['candidate_index']
            status, cached_energy, coords = m.rdkit_uff_optimize(candidates[index], max_iters=50)
            probe = Chem.Mol(rd)
            xyz = Chem.Conformer(probe.GetNumAtoms())
            for i, point in enumerate(candidates[index]):
                xyz.SetAtomPosition(i, point)
            probe.AddConformer(xyz)
            field = AllChem.UFFGetMoleculeForceField(probe, vdwThresh=10.0,
                                                    ignoreInterfragInteractions=True)
            rd_status = field.Minimize(maxIts=50)
            pos = tuple(x for point in conf['coordinates'] for x in point)
            rd_energy = field.CalcEnergy(pos)
            rows.append({'smiles': smiles, 'candidate_index': index,
                         'converged': conf['converged'], 'single_status': status,
                         'rdkit_status': rd_status, 'energy': conf['energy'],
                         'rdkit_energy_at_compact_coordinates': rd_energy,
                         'single_api_cached_energy': cached_energy,
                         'max_coordinate_difference_to_single': max(
                             abs(a-b) for p,q in zip(conf['coordinates'], coords) for a,b in zip(p,q))})
    counts = Counter()
    for r in rows:
        counts['candidates'] += 1
        counts['coordinate_mismatch'] += r['max_coordinate_difference_to_single'] > 1e-8
        counts['status_mismatch'] += r['converged'] != (r['single_status'] == 0)
        counts['rdkit_status_mismatch'] += r['converged'] != (r['rdkit_status'] == 0)
        counts['energy_mismatch'] += abs(r['energy'] - r['rdkit_energy_at_compact_coordinates']) > (
            1e-6 + 1e-8 * abs(r['rdkit_energy_at_compact_coordinates']))
    output = {'script_sha256': sha(__file__), 'chematic': chematic.__version__,
              'chematic_extension_sha256': sha(chematic.chematic.__file__), 'rdkit': rdBase.rdkitVersion,
              'rdkit_extension_sha256': sha(rdBase.__file__), 'python': sys.version,
              'platform': platform.platform(), 'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps(output['counts'], sort_keys=True))

if __name__ == '__main__':
    main()
