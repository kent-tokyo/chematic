#!/usr/bin/env python3
"""Post-hoc RDKit tautomer-key comparison of the 32 Cleanup audit rows."""
import argparse
import hashlib
import json
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'


def compare(a, b):
    first, second = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if first is None or second is None:
        return {'status': 'unparseable'}
    try:
        enum = rdMolStandardize.TautomerEnumerator()
        keys = [Chem.MolToSmiles(enum.Canonicalize(m), canonical=True, isomericSmiles=True)
                for m in (first, second)]
        return {'status': 'same_key' if keys[0] == keys[1] else 'different_key',
                'actual_key': keys[0], 'expected_key': keys[1]}
    except (ValueError, RuntimeError) as exc:
        return {'status': 'error', 'error': str(exc)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('requires RDKit 2025.09.3')
    RDLogger.DisableLog('rdApp.*')
    originals = (DATA / 'results.json').read_bytes()
    memory = (DATA / 'in-memory.json').read_bytes()
    cases = json.loads(originals)['cases']
    selected = {r['index'] for r in json.loads(memory)['rows']
                if r['assessment'] == 'chemical_difference'}
    rows = [{'index': c['index'], **compare(c['actual'], c['expected'])}
            for c in cases if c['index'] in selected]
    if len(rows) != len(selected):
        raise ValueError('source records are missing or duplicated')
    counts = {s: sum(r['status'] == s for r in rows)
              for s in ('same_key', 'different_key', 'unparseable', 'error')}
    report = {'scope': 'post-hoc canonical tautomer keys, not independent chemical adjudication',
              'rdkit': rdkit.__version__, 'results_sha256': hashlib.sha256(originals).hexdigest(),
              'in_memory_sha256': hashlib.sha256(memory).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'counts': counts, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(counts)


if __name__ == '__main__':
    main()
