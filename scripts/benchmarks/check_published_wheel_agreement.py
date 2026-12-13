#!/usr/bin/env python3
"""Compare two records from compare_published_wheels.py.

Exit 0 for identical decisions/results, 1 for differences, and 2 if the input
conditions differ. Host metadata equality does not prove the hosts are identical.
"""
import argparse
import json
import math
import sys
from pathlib import Path

CONDITIONS = ('schema', 'corpus_sha256', 'rows', 'patterns', 'query_rows', 'threshold',
              'machine', 'platform', 'python', 'thread_settings', 'cpu_count')


def valid_sha256(value):
    return (isinstance(value, str) and len(value) == 64
            and all(c in '0123456789abcdef' for c in value))


def validate_smarts_evidence(item):
    patterns = item['patterns']
    if not isinstance(patterns, list) or not all(isinstance(p, str) for p in patterns):
        return False
    rows = item['rows']
    failures = item['parse_failed_indices']
    if (any(type(i) is not int or i < 0 or i >= rows for i in failures)
            or sorted(set(failures)) != failures):
        return False
    failed = set(failures)
    for i, decision in enumerate(item['smarts_decisions']):
        if i in failed:
            if decision is not None:
                return False
        elif (not isinstance(decision, list)
              or any(type(j) is not int or j < 0 or j >= len(patterns) for j in decision)
              or sorted(set(decision)) != decision):
            return False
    return True


def validate_search_evidence(item):
    rows = item['rows']
    rejected = item['failed_indices']
    queries = item['query_rows']
    if (any(type(i) is not int or i < 0 or i >= rows for i in rejected)
            or sorted(set(rejected)) != rejected
            or any(type(i) is not int or i < 0 or i >= rows for i in queries)):
        return False
    refused = item.get('query_failed_indices', [])
    if (not isinstance(refused, list) or any(type(i) is not int or i < 0 or i >= len(queries) for i in refused)
            or sorted(set(refused)) != refused):
        return False
    refused = set(refused)
    rejected = set(rejected)
    for query, hits in enumerate(item['search_results']):
        if query in refused:
            if hits is not None:
                return False
            continue
        if not isinstance(hits, list):
            return False
        seen = set()
        previous_score = float('inf')
        for hit in hits:
            if (not isinstance(hit, list) or len(hit) != 2 or type(hit[0]) is not int
                    or hit[0] < 0 or hit[0] >= rows or hit[0] in rejected or hit[0] in seen
                    or isinstance(hit[1], bool) or not isinstance(hit[1], (int, float))
                    or not math.isfinite(hit[1]) or not item['threshold'] <= hit[1] <= 1
                    or hit[1] > previous_score):
                return False
            seen.add(hit[0])
            previous_score = hit[1]
    return True


def compare(left, right):
    if not isinstance(left, dict) or not isinstance(right, dict):
        return {'comparable': False, 'error': 'records must be objects'}, 2
    mismatch = [key for key in CONDITIONS if key not in left or key not in right or left[key] != right[key]]
    if mismatch:
        return {'comparable': False, 'different_conditions': mismatch}, 2
    fields = ('failed_indices', 'parse_failed_indices', 'smarts_decisions', 'search_results')
    missing = [key for key in fields if not isinstance(left.get(key), list) or not isinstance(right.get(key), list)]
    if missing:
        return {'comparable': False, 'missing_results': missing}, 2
    if any(type(item['cpu_count']) is not int or item['cpu_count'] < 1 for item in (left, right)):
        return {'comparable': False, 'error': 'invalid CPU count'}, 2
    if left['schema'] != 'chematic-published-wheel-comparison/1':
        return {'comparable': False, 'error': 'unsupported schema'}, 2
    for item in (left, right):
        if any(not valid_sha256(item.get(key)) for key in ('corpus_sha256', 'wheel_sha256', 'native_sha256')):
            return {'comparable': False, 'error': 'invalid artifact or corpus digest'}, 2
        if not isinstance(item.get('version'), str) or not item['version']:
            return {'comparable': False, 'error': 'missing package version'}, 2
        if (type(item['rows']) is not int or item['rows'] < 1
                or not isinstance(item['query_rows'], list) or not item['query_rows']
                or isinstance(item['threshold'], bool)
                or not isinstance(item['threshold'], (int, float))
                or not math.isfinite(item['threshold']) or not 0 <= item['threshold'] <= 1
                or len(item['smarts_decisions']) != item['rows']
                or len(item['search_results']) != len(item['query_rows'])):
            return {'comparable': False, 'error': 'incomplete decisions or search results'}, 2
    if not all(validate_smarts_evidence(item) for item in (left, right)):
        return {'comparable': False, 'error': 'invalid SMARTS evidence'}, 2
    if 'query_failed_indices' in left or 'query_failed_indices' in right:
        if not isinstance(left.get('query_failed_indices'), list) or not isinstance(right.get('query_failed_indices'), list):
            return {'comparable': False, 'missing_results': ['query_failed_indices']}, 2
        fields += ('query_failed_indices',)
    if not all(validate_search_evidence(item) for item in (left, right)):
        return {'comparable': False, 'error': 'invalid search evidence'}, 2
    for item in (left, right):
        if (type(item.get('index_rows')) is not int
                or item['index_rows'] + len(item['failed_indices']) != item['rows']):
            return {'comparable': False, 'error': 'invalid index row count'}, 2
    if 'query_failed_indices' in fields:
        for item in (left, right):
            parse_failures = set(item['parse_failed_indices'])
            expected_refusals = [i for i, row in enumerate(item['query_rows'])
                                 if row in parse_failures]
            if item['query_failed_indices'] != expected_refusals:
                return {'comparable': False, 'error': 'query refusals disagree with parse failures'}, 2
    differences = {}
    for key in fields:
        a, b = left[key], right[key]
        indices = [i for i in range(max(len(a), len(b))) if i >= len(a) or i >= len(b) or a[i] != b[i]]
        differences[key] = {'different_count': len(indices), 'different_indices': indices}
    identical = all(v['different_count'] == 0 for v in differences.values())
    return {'comparable': True, 'identical': identical, 'versions': [left.get('version'), right.get('version')],
            'differences': differences}, 0 if identical else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('left', type=Path)
    parser.add_argument('right', type=Path)
    args = parser.parse_args()
    try:
        left = json.loads(args.left.read_text())
        right = json.loads(args.right.read_text())
        result, code = compare(left, right)
    except (OSError, ValueError, TypeError) as error:
        print(f'cannot compare records: {error}', file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return code


if __name__ == '__main__':
    raise SystemExit(main())
