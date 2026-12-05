#!/usr/bin/env python3
"""Exercise the Python v4 checked-MMFF report on the Platinum development sample."""
import argparse
import gzip
import json
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger

from etdg_v4_platinum_development import (
    ARCHIVE_HASH, check_wheels, indexed_graph_equal, prepare_geometry_checks, score, sha,
)
from etdg_v4_sequential_differential import labels


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if sha(args.archive) != ARCHIVE_HASH:
        p.error('archive differs from the pinned development input')
    checked = check_wheels(args.candidate_wheel, args.rdkit_wheel)
    with gzip.open(args.baseline, 'rt') as f:
        selected_data = json.load(f)
    if selected_data['archive_sha256'] != sha(args.archive) or selected_data['rdkit_wheel_sha256'] != sha(args.rdkit_wheel):
        p.error('baseline archive or reference wheel mismatch')
    selected = {r['index']: r for r in selected_data['rows']
                if r.get('checked', {}).get('status') == 'ok'}
    if not selected:
        raise ValueError('baseline contains no checked conformers')
    RDLogger.DisableLog('rdApp.*')
    rows = []
    with gzip.open(args.archive, 'rb') as stream:
        for index, reference in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index not in selected:
                continue
            item = selected[index]
            if reference is None or reference.GetProp('_Name') != item['name']:
                raise ValueError(f'{index}: reference identity mismatch')
            graph = Chem.MolFromSmiles(item['smiles'])
            mapping = reference.GetSubstructMatch(graph, useChirality=True)
            if len(mapping) != graph.GetNumAtoms() or len(mapping) != reference.GetNumHeavyAtoms():
                raise ValueError(f'{index}: incomplete heavy reference mapping')
            ref = Chem.Mol(graph)
            conf = Chem.Conformer(graph.GetNumAtoms())
            for i, source in enumerate(mapping):
                conf.SetAtomPosition(i, reference.GetConformer().GetAtomPosition(source))
            ref.AddConformer(conf)
            mol = Chem.AddHs(graph)
            native = chematic.from_smiles(item['smiles']).add_hydrogens()
            if not indexed_graph_equal(native, mol):
                raise ValueError(f'{index}: indexed graph mismatch')
            row = {'index': index, 'name': item['name']}
            try:
                report = native.etkdg_embed_multiple_confs_mmff_corrected_report(
                    1, random_seed=42, et_version=4, max_mmff_iters=1000)
                for conformer in report['conformers']:
                    coords = conformer.pop('coordinates')
                    conformer.update(score(mol, graph, ref, coords, prepare_geometry_checks(mol), labels(mol)))
                row['report'] = report
            except Exception as error:
                row['error'] = f'{type(error).__name__}: {error}'
            rows.append(row)
    if len(rows) != len(selected):
        raise ValueError('not all baseline records were found')
    output = {'archive_sha256': sha(args.archive), 'baseline_sha256': sha(args.baseline),
              'candidate_wheel_sha256': sha(args.candidate_wheel), 'rdkit_wheel_sha256': sha(args.rdkit_wheel),
              'checked_rdkit_files': checked, 'script_sha256': sha(__file__), 'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print('selected:', len(rows), 'converged:', sum(
        len(r.get('report', {}).get('conformers', [])) == 1 and r['report']['conformers'][0]['outcome'] == 'converged'
        for r in rows))


if __name__ == '__main__':
    main()
