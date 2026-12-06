#!/usr/bin/env python3
"""Evaluate RDKit-style enumeration ambiguity on an exposed MOL2 comparison."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import platform
import sys

import chematic
from rdkit import rdBase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('prior_summary', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    reference_raw = args.reference.read_bytes()
    reference = json.loads(gzip.decompress(reference_raw))
    prior = json.loads(gzip.decompress(args.prior_summary.read_bytes()))
    if (reference['rdkit'] != rdBase.rdkitVersion or prior['rdkit'] != rdBase.rdkitVersion
            or len(reference['rows']) != 882 or len(prior['rows']) != 882
            or prior['source_report_sha256'] != hashlib.sha256(reference_raw).hexdigest()):
        parser.error('unexpected reference, summary or RDKit version')
    categories = {row['index']: row for row in prior['rows']}
    if len(categories) != 882 or set(categories) != {r['index'] for r in reference['rows']}:
        parser.error('reference and summary indices differ')
    counts, rows = Counter(), []
    for case in reference['rows']:
        prior_row = categories[case['index']]
        try:
            count = chematic.from_smiles(case['expected']).rdkit_stereoisomer_count()
            multiple = count > 1
            error = None
        except Exception as exc:
            count, multiple, error = None, None, f'{type(exc).__name__}: {exc}'
        category = prior_row['category']
        previous = prior_row['atom_risk'] or prior_row['ez_risk']
        counts[f'{category}_rows'] += 1
        counts[f'{category}_previous_flagged'] += previous
        counts[f'{category}_enumeration_flagged'] += multiple is True
        counts[f'{category}_combined_flagged'] += previous or multiple is True
        counts[f'{category}_unevaluable'] += multiple is None
        rows.append({'index': case['index'], 'category': category, 'previous_flagged': previous,
                     'multiple': multiple, 'count': str(count) if count is not None else None,
                     'error': error})
    result = {'reference_sha256': hashlib.sha256(reference_raw).hexdigest(),
              'prior_summary_sha256': hashlib.sha256(args.prior_summary.read_bytes()).hexdigest(),
              'extension_sha256': hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'rdkit': rdBase.rdkitVersion, 'python': sys.version, 'platform': platform.platform(),
              'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
