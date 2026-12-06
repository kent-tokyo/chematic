#!/usr/bin/env python3
"""Summarize paired wheel differential outputs without hiding parse failures."""
import argparse
from collections import Counter
import json
from pathlib import Path

from rdkit import Chem, RDLogger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    base = json.loads(args.baseline.read_text())
    cand = json.loads(args.candidate.read_text())
    if (base['corpus_sha256'] != cand['corpus_sha256'] or base['rdkit'] != cand['rdkit']
            or len(base['rows']) != len(cand['rows'])):
        parser.error('the corpus, comparator and row counts must agree')
    counts, changed = Counter(), []
    for old, new in zip(base['rows'], cand['rows']):
        if old['i'] != new['i'] or old.get('source') != new.get('source'):
            parser.error('input rows differ')
        if 'error' in old or 'error' in new:
            counts['conversion_error'] += 1
            changed.append({'i': old['i'], 'baseline': old, 'candidate': new})
            continue
        src, before, after = old['source'], old['result'], new['result']
        counts['rows'] += 1
        counts['source_unreadable'] += src is None
        counts['old_unreadable'] += before is None
        counts['new_unreadable'] += after is None
        counts['old_exact'] += src is not None and before == src
        counts['new_exact'] += src is not None and after == src
        counts['unchanged'] += before == after
        if before == after:
            continue
        counts['changed'] += 1
        counts['lost_readability'] += before is not None and after is None
        counts['gained_readability'] += before is None and after is not None
        counts['exact_improved'] += src is not None and after == src and before != src
        counts['exact_regressed'] += src is not None and before == src and after != src
        if src is not None and before is not None and after is not None:
            molecules = [Chem.MolFromSmiles(s) for s in (src, before, after)]
            if any(m is None for m in molecules):
                raise ValueError(f"canonical SMILES did not reparse at row {old['i']}")
            expected_charge, old_charge, new_charge = map(Chem.GetFormalCharge, molecules)
            counts['total_charge_improved'] += new_charge == expected_charge and old_charge != expected_charge
            counts['total_charge_regressed'] += old_charge == expected_charge and new_charge != expected_charge
        changed.append({'i': old['i'], 'source': src, 'before': before, 'after': after})
    result = {'corpus_sha256': base['corpus_sha256'], 'rdkit': base['rdkit'],
              'baseline_extension_sha256': base['extension_sha256'],
              'candidate_extension_sha256': cand['extension_sha256'],
              'counts': dict(counts), 'changed': changed}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
