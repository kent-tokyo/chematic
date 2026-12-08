#!/usr/bin/env python3
"""Explain three fused O-/N+ Cleanup differences against pinned RDKit."""
import argparse
import hashlib
import json
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

from audit_cleanup_metal_h import verify_wheel, WHEEL_SHA

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'
RULE = ('[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]'
        '>>[*-0:1]=[c:2]:[*:3]:[*:4]:[*+0:5]')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--wheel', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3' or chematic.__version__ != '1.3.3':
        raise SystemExit('requires RDKit 2025.09.3 and pinned candidate')
    RDLogger.DisableLog('rdApp.*')
    verified = verify_wheel(args.wheel)
    source = (DATA / 'results.json').read_bytes()
    memory = (DATA / 'in-memory.json').read_bytes()
    cases = {c['index']: c for c in json.loads(source)['cases']}
    differences = {r['index']: r for r in json.loads(memory)['rows']}
    normalizer = rdMolStandardize.NormalizerFromData(
        'isolated_1_5_rule\t' + RULE + '\n', rdMolStandardize.CleanupParameters())
    rows = []
    for index in (1497, 1630, 2677):
        case = cases[index]
        change = differences[index]['charge_or_h_differences']
        if len(change) != 2 or {x['element'] for x in change} != {'N', 'O'}:
            raise ValueError(f'unexpected atom differences: {index}')
        oxygen = next(x['atom'] for x in change if x['element'] == 'O')
        nitrogen = next(x['atom'] for x in change if x['element'] == 'N')
        original = Chem.MolFromSmiles(case['input'])
        if original is None:
            raise ValueError(f'input parse failed: {index}')
        path = Chem.GetShortestPath(original, oxygen, nitrogen)
        if len(path) != 5:
            raise ValueError(f'unexpected charge separation: {index}')
        isolated = Chem.Mol(original)
        normalizer.normalizeInPlace(isolated)
        full = rdMolStandardize.Cleanup(original)
        candidate = chematic.from_smiles(case['input']).cleanup()
        def charge_pair(mol):
            return [mol.GetAtomWithIdx(oxygen).GetFormalCharge(),
                    mol.GetAtomWithIdx(nitrogen).GetFormalCharge()]
        isolated_output = Chem.MolToSmiles(isolated, canonical=True, isomericSmiles=True)
        full_output = Chem.MolToSmiles(full, canonical=True, isomericSmiles=True)
        candidate_output = candidate.rdkit_smiles
        cand_charges = [candidate.atom_table[oxygen][2], candidate.atom_table[nitrogen][2]]
        record = {'index': index, 'input': case['input'], 'path_indices': list(path),
                  'input_charges_O_N': charge_pair(original),
                  'single_rule_charges_O_N': charge_pair(isolated),
                  'cleanup_charges_O_N': charge_pair(full),
                  'candidate_charges_O_N': cand_charges,
                  'single_rule_output': isolated_output, 'rdkit_cleanup_output': full_output,
                  'candidate_output': candidate_output,
                  'rdkit_output_reparseable': Chem.MolFromSmiles(full_output) is not None,
                  'candidate_output_reparseable_by_rdkit': Chem.MolFromSmiles(candidate_output) is not None}
        if (record['input_charges_O_N'] != [-1, 1]
                or record['single_rule_charges_O_N'] != [0, 0]
                or record['cleanup_charges_O_N'] != [0, 0]
                or record['candidate_charges_O_N'] != [-1, 1]
                or record['rdkit_output_reparseable']
                or not record['candidate_output_reparseable_by_rdkit']):
            raise ValueError(f'observation changed: {index}')
        rows.append(record)
    report = {'candidate_wheel_sha256': WHEEL_SHA, 'candidate_files_verified': verified,
              'rdkit_version': rdkit.__version__, 'rule': RULE,
              'cases_sha256': hashlib.sha256(source).hexdigest(),
              'in_memory_sha256': hashlib.sha256(memory).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('verified fused-charge rows', len(rows), 'candidate files', verified)


if __name__ == '__main__':
    main()
