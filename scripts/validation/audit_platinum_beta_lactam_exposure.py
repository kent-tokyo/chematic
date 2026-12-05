#!/usr/bin/env python3
"""Audit the already-consumed beta-lactam records against the original split."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPLIT = ROOT / 'validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json'
EXPECTED_SPLIT = 'da9b171d80e2fb4c1da8b443dcbb886660050ce4834ad2ebb4c5a9996818b16b'
FILES = [
    'benchmarks/2026-12-05-relaxed-ring-nitrogen/targeted-baseline.json.gz',
    'benchmarks/2026-12-05-relaxed-ring-nitrogen/targeted-relaxed.json.gz',
    'benchmarks/2026-12-05-beta-lactam-scope/platinum-limited.json.gz',
    'benchmarks/2026-12-05-preembedded-checked-mmff/platinum-reference.json.gz',
]
EXPECTED = {737: '4KR_4KOR_A', 1566: 'FPM_3BFF_C', 1799: 'J01_2XF3_A',
            1880: 'KOV_4KOV_A', 2251: 'PNN_1GM7_B'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if sha(SPLIT) != EXPECTED_SPLIT:
        parser.error('audited split differs from the pinned input')
    split = json.loads(SPLIT.read_text())
    by_index = {row['index']: row for row in split['rows']}
    if any(by_index.get(i, {}).get('name') != name for i, name in EXPECTED.items()):
        parser.error('selected record identities differ from audited split')
    files = {}
    for relative in FILES:
        path = ROOT / relative
        with gzip.open(path, 'rt') as stream:
            result = json.load(stream)
        actual = {row['index']: row['name'] for row in result['rows']}
        if len(result['rows']) != len(EXPECTED) or actual != EXPECTED:
            raise ValueError(f'{relative}: selected identities differ')
        files[relative] = {'sha256': sha(path), 'candidate_wheel_sha256': result['candidate_wheel_sha256']}
    records = []
    for index in sorted(EXPECTED):
        row = by_index[index]
        same = [r['index'] for r in split['rows'] if r['scaffold_sha256'] == row['scaffold_sha256']]
        records.append({'index': index, 'name': row['name'], 'original_split': row['split'],
                        'scaffold_sha256': row['scaffold_sha256'], 'same_split_source_scaffold_indices': same,
                        'state_for_these_candidates': 'exposed_development'})
    output = {'split_path': str(SPLIT.relative_to(ROOT)), 'split_sha256': sha(SPLIT),
              'script_sha256': sha(Path(__file__)), 'historical_results': files,
              'record_reference_observation': 'All five records and their reference geometries were inspected during exploratory work.',
              'historical_scan_scope': 'The source archive was scanned by graph pattern during exploratory selection; this event is attested by the session history, not by these result files alone.',
              'sealed_status': 'The source is not an unused independent source for these candidates. Record 737 was labelled holdout in the original split and is now exposed. No conclusion is made about other candidates or other holdout sources.',
              'records': records}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print('audited', len(records), 'original holdout records', sum(r['original_split'] == 'holdout' for r in records))


if __name__ == '__main__':
    main()
