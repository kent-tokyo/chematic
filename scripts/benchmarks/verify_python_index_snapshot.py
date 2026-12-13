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


def validate_evidence(record):
    rows = record['input_rows']
    rejected = record['failed_indices']
    queries = record['query_rows']
    results = record['results']
    threshold = record['threshold']
    if (isinstance(threshold, bool) or not isinstance(threshold, (int, float))
            or not math.isfinite(threshold) or not 0 <= threshold <= 1):
        raise ValueError('invalid threshold')
    if type(record['snapshot_bytes']) is not int or record['snapshot_bytes'] <= 0:
        raise ValueError('invalid snapshot size')
    if type(rows) is not int or rows < 1 or type(record['indexed']) is not int:
        raise ValueError('invalid input or index count')
    if (not isinstance(rejected, list) or any(type(i) is not int or i < 0 or i >= rows for i in rejected)
            or sorted(set(rejected)) != rejected or record['indexed'] + len(rejected) != rows):
        raise ValueError('invalid failed indices or index count')
    if (not isinstance(queries, list) or not queries or any(type(i) is not int or i < 0 or i >= rows for i in queries)
            or not isinstance(results, list) or len(results) != len(queries)):
        raise ValueError('invalid query or result count')
    rejected = set(rejected)
    for query, hits in zip(queries, results):
        if query in rejected:
            if hits is not None:
                raise ValueError('refused query has results')
            continue
        if not isinstance(hits, list):
            raise ValueError('missing search results')
        seen = set()
        previous_score = float('inf')
        for hit in hits:
            if (not isinstance(hit, list) or len(hit) != 2 or type(hit[0]) is not int
                    or hit[0] < 0 or hit[0] >= rows or hit[0] in rejected or hit[0] in seen
                    or isinstance(hit[1], bool) or not isinstance(hit[1], (int, float))
                    or not math.isfinite(hit[1]) or not threshold <= hit[1] <= 1
                    or hit[1] > previous_score):
                raise ValueError('invalid search hit')
            seen.add(hit[0])
            previous_score = hit[1]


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
        validate_evidence(record)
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
