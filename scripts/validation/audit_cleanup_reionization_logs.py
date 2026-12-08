#!/usr/bin/env python3
"""Capture deterministic RDKit reionizer diagnostics for traced Cleanup rows."""
import argparse
import hashlib
import json
import logging
from pathlib import Path
import re

import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'


class Events(logging.Handler):
    def __init__(self):
        super().__init__()
        self.events = []

    def emit(self, record):
        message = re.sub(r'^\[\d\d:\d\d:\d\d\]\s*', '', record.getMessage())
        message = ' '.join(message.split())
        if 'Moved proton' in message or 'Aborting reionization' in message:
            self.events.append(message)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('requires RDKit 2025.09.3')
    rdBase.LogToPythonLogger()
    RDLogger.EnableLog('rdApp.info')
    logger = logging.getLogger('rdkit')
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    handler = Events()
    logger.addHandler(handler)
    source = (DATA / 'results.json').read_bytes()
    trace = (DATA / 'reionization-stage-diagnostic.json').read_bytes()
    cases = {case['index']: case for case in json.loads(source)['cases']}
    stages = json.loads(trace)['rows']
    rows = []
    for stage in stages:
        index = stage['index']
        mol = Chem.MolFromSmiles(cases[index]['input'])
        if mol is None:
            raise ValueError(f'input parse failed: {index}')
        mol = Chem.RemoveHs(mol)
        rdMolStandardize.MetalDisconnector().DisconnectInPlace(mol)
        rdMolStandardize.NormalizeInPlace(mol)
        handler.events.clear()
        rdMolStandardize.ReionizeInPlace(mol)
        states = [[mol.GetAtomWithIdx(i).GetFormalCharge(), mol.GetAtomWithIdx(i).GetTotalNumHs()]
                  for i in stage['atoms']]
        if states != stage['after_rdkit_reionize']:
            raise ValueError(f'stage trace mismatch: {index}')
        events = list(handler.events)
        rows.append({'index': index, 'rdkit_stage_changed': stage['rdkit_stage_changed'],
                     'aborted_to_avoid_loop': any('Aborting reionization' in e for e in events),
                     'events': events})
    report = {'scope': 'RDKit info logs, not a chemical correctness verdict',
              'rdkit_version': rdkit.__version__, 'cases_sha256': hashlib.sha256(source).hexdigest(),
              'stage_sha256': hashlib.sha256(trace).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'counts': {'rows': len(rows),
                         'loop_avoidance_logged': sum(r['aborted_to_avoid_loop'] for r in rows),
                         'loop_avoidance_and_tracked_state_changed': sum(r['aborted_to_avoid_loop'] and r['rdkit_stage_changed'] for r in rows)},
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(report['counts'])


if __name__ == '__main__':
    main()
