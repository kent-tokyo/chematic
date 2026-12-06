#!/usr/bin/env python3
"""Evaluate MOL2 report candidate warnings on an exposed reader comparison."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('prepare', 'compare'))
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reports', type=Path)
    args = parser.parse_args()
    raw = args.reference.read_bytes()
    reference = json.loads(gzip.decompress(raw))
    if reference['rdkit'] != rdBase.rdkitVersion or len(reference['rows']) != 882:
        parser.error('expected the 882-row comparison and matching RDKit version')
    if args.phase == 'prepare':
        args.output.write_text(''.join(f"{r['index']}\t{r['expected']}\n" for r in reference['rows']))
        return
    if args.reports is None:
        parser.error('--reports is required for compare')
    raw_reports = args.reports.read_bytes()
    reports = {}
    for line in raw_reports.splitlines():
        row = json.loads(line)
        if row['index'] in reports:
            raise ValueError('duplicate report index')
        reports[row['index']] = row['report']
    indices = [row['index'] for row in reference['rows']]
    if len(set(indices)) != len(indices) or set(indices) != set(reports):
        parser.error('report indices do not match the comparison')
    RDLogger.DisableLog('rdApp.*')
    counts, rows = Counter(), []
    for row in reference['rows']:
        source, result = map(Chem.MolFromSmiles, (row['expected'], row['old']))
        if source is None or result is None:
            raise ValueError(f"SMILES parse failed at row {row['index']}")
        if row['old'] == row['expected']:
            category = 'exact'
        elif result.HasSubstructMatch(source, useChirality=True) \
                and not source.HasSubstructMatch(result, useChirality=True):
            category = 'extra_stereo'
        elif result.HasSubstructMatch(source, useChirality=False) \
                and not result.HasSubstructMatch(source, useChirality=True):
            category = 'source_stereo_incompatible'
        else:
            category = 'other'
        report = reports[row['index']]
        atom_risk = bool(report['unconfigured_potential_stereo_atoms'])
        ez_risk = report['unconfigured_potential_ez_count'] > 0
        flagged = atom_risk or ez_risk
        counts[f'{category}_rows'] += 1
        counts[f'{category}_flagged'] += flagged
        if category == 'source_stereo_incompatible':
            counts['incompatible_with_configured_atom'] += bool(report['configured_stereo_atoms'])
        counts['flagged_atom'] += atom_risk
        counts['flagged_ez'] += ez_risk
        rows.append({'index': row['index'], 'category': category, 'atom_risk': atom_risk,
                     'ez_risk': ez_risk, 'configured_atoms': report['configured_stereo_atoms'],
                     'directional_bonds': report['directional_bonds']})
    result = {'rdkit': rdBase.rdkitVersion, 'source_report_sha256': hashlib.sha256(raw).hexdigest(),
              'risk_reports_sha256': hashlib.sha256(raw_reports).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
