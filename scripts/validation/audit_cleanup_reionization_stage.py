#!/usr/bin/env python3
"""Trace the remaining Cleanup charge/H differences through RDKit stages."""
import argparse
import hashlib
import json
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'
EXPLAINED_ELSEWHERE = {1497, 1630, 2677, 2025, 2203}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('requires RDKit 2025.09.3')
    RDLogger.DisableLog('rdApp.*')
    source = (DATA / 'results.json').read_bytes()
    memory = (DATA / 'in-memory.json').read_bytes()
    cases = {c['index']: c for c in json.loads(source)['cases']}
    pending = [r for r in json.loads(memory)['rows']
               if r['assessment'] == 'chemical_difference' and r['index'] not in EXPLAINED_ELSEWHERE]
    rows = []
    for case in pending:
        index = case['index']
        changes = case['charge_or_h_differences']
        mol = Chem.MolFromSmiles(cases[index]['input'])
        if mol is None:
            raise ValueError(f'input parse failed: {index}')
        mol = Chem.RemoveHs(mol)
        rdMolStandardize.MetalDisconnector().DisconnectInPlace(mol)
        rdMolStandardize.NormalizeInPlace(mol)
        def states():
            result = []
            for change in changes:
                atom = mol.GetAtomWithIdx(change['atom'])
                if atom.GetSymbol() != change['element']:
                    raise ValueError(f'atom alignment differs: {index}')
                result.append([atom.GetFormalCharge(), atom.GetTotalNumHs()])
            return result
        before = states()
        rdMolStandardize.ReionizeInPlace(mol)
        after = states()
        candidate = [change['chematic_charge_h'] for change in changes]
        expected = [change['rdkit_charge_h'] for change in changes]
        if after != expected:
            raise ValueError(f'final RDKit states differ from prior audit: {index}')
        rows.append({'index': index, 'atoms': [change['atom'] for change in changes],
                     'elements': [change['element'] for change in changes],
                     'before_rdkit_reionize': before, 'after_rdkit_reionize': after,
                     'candidate_cleanup': candidate, 'rdkit_stage_changed': before != after,
                     'candidate_matches_before_at_tracked_atoms': before == candidate})
    if len(rows) != 27:
        raise ValueError('unexpected selected row count')
    report = {'scope': 'RDKit stage trace only at previously identified differing atoms',
              'rdkit_version': rdkit.__version__,
              'cases_sha256': hashlib.sha256(source).hexdigest(),
              'in_memory_sha256': hashlib.sha256(memory).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'counts': {'rows': len(rows), 'rdkit_reionization_changed': sum(r['rdkit_stage_changed'] for r in rows),
                         'candidate_matches_before_at_tracked_atoms': sum(r['candidate_matches_before_at_tracked_atoms'] for r in rows)},
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(report['counts'])


if __name__ == '__main__':
    main()
