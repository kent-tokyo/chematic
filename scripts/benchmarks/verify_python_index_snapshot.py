#!/usr/bin/env python3
"""Validate and summarize comparable Python snapshot benchmark records."""
import argparse
import gzip
import json
import math
import statistics
from pathlib import Path

MATCH_FIELDS = ('schema', 'version', 'python', 'platform', 'machine', 'thread_settings',
                'input_sha256', 'input_rows', 'query_rows', 'threshold', 'fp',
                'indexed', 'failed_indices', 'results', 'snapshot_sha256', 'snapshot_bytes')


def read_record(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8') as source:
        return json.load(source, parse_constant=lambda value: (_ for _ in ()).throw(ValueError(f'non-finite JSON: {value}')))


def summarize(records):
    if not records:
        raise ValueError('no records provided')
    expected = records[0]
    for key in MATCH_FIELDS:
        if key not in expected:
            raise ValueError(f'missing field: {key}')
    if expected['schema'] != 'chematic-python-snapshot-bench/1':
        raise ValueError('unsupported benchmark schema')
    times = {'build_ms': [], 'save_ms': [], 'load_ms': []}
    memory = {'build': [], 'load': []}
    for record in records:
        for key in MATCH_FIELDS:
            if key not in record or record[key] != expected[key]:
                raise ValueError(f'incompatible records: {key}')
        phase = record.get('phase')
        if phase not in memory:
            raise ValueError('invalid phase')
        for field in (('build_ms', 'save_ms') if phase == 'build' else ('load_ms',)):
            value = record.get(field)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
                raise ValueError(f'invalid timing: {field}')
            times[field].append(value)
        rss = record.get('peak_rss_bytes')
        if isinstance(rss, bool) or not isinstance(rss, int) or rss <= 0:
            raise ValueError('invalid peak RSS')
        memory[phase].append(rss)
    if not memory['build'] or not memory['load']:
        raise ValueError('both build and load records are required')
    return {'build_runs': len(memory['build']), 'load_runs': len(memory['load']),
            'median_ms': {key: statistics.median(values) for key, values in times.items()},
            'median_peak_rss_bytes': {key: statistics.median(values) for key, values in memory.items()},
            'input_sha256': expected['input_sha256'], 'snapshot_sha256': expected['snapshot_sha256']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', nargs='+', type=Path)
    args = parser.parse_args()
    if len(set(path.resolve() for path in args.records)) != len(args.records):
        parser.error('duplicate record path')
    try:
        result = summarize([read_record(path) for path in args.records])
    except (OSError, ValueError, TypeError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
