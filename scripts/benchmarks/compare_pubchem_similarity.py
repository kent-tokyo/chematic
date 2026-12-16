#!/usr/bin/env python3
"""Compare IDs, scores and paired timing from bench_pubchem_similarity.py."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import statistics


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', type=Path)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--score-tolerance', type=float, default=1e-6)
    a = p.parse_args()
    if not math.isfinite(a.score_tolerance) or a.score_tolerance < 0:
        p.error('--score-tolerance must be finite and nonnegative')
    rows = json.loads(a.input.read_text())
    if not rows:
        raise ValueError('empty observations')
    by_block = {}
    for row in rows:
        block = by_block.setdefault(row['block'], {})
        if row['arm'] in block:
            raise ValueError(f'duplicate arm in block {row["block"]}')
        block[row['arm']] = row
    mismatches = []
    max_error = 0.0
    comparisons = 0
    timing = {}
    recorded_hashes = [row.get('input_hashes') for row in rows]
    if any(value is not None for value in recorded_hashes):
        if any(value is None or value != recorded_hashes[0] for value in recorded_hashes):
            raise ValueError('input hashes differ or are missing across observations')
    for block_id, arms in sorted(by_block.items()):
        if set(arms) != {'base', 'candidate', 'fpsim2'}:
            raise ValueError(f'incomplete block {block_id}')
        if len({x['rows'] for x in arms.values()}) != 1:
            raise ValueError(f'index size differs in block {block_id}')
        expected_positions = None
        expected_cids = None
        for threshold in ('0.7', '0.9', '0.99', '1.0'):
            maps = {arm: {q['position']: q for q in value['records'][threshold]}
                    for arm, value in arms.items()}
            if any(len(maps[arm]) != len(value['records'][threshold]) for arm, value in arms.items()):
                raise ValueError(f'duplicate query position in block {block_id}')
            if not maps['base'] or len({tuple(sorted(m)) for m in maps.values()}) != 1:
                raise ValueError(f'query positions are empty or differ in block {block_id}')
            positions = tuple(sorted(maps['base']))
            cids = tuple(maps['base'][pos]['cid'] for pos in positions)
            if expected_positions is None:
                expected_positions, expected_cids = positions, cids
            elif positions != expected_positions or cids != expected_cids:
                raise ValueError(f'query coverage differs between thresholds in block {block_id}')
            for position in positions:
                b, c, f = (maps[arm][position] for arm in ('base', 'candidate', 'fpsim2'))
                if len({b['cid'], c['cid'], f['cid']}) != 1:
                    raise ValueError('query CID mismatch')
                for arm_name, query in (('base', b), ('candidate', c), ('fpsim2', f)):
                    if type(query['time_ns']) is not int or query['time_ns'] <= 0:
                        raise ValueError(f'{arm_name} returned an invalid timing')
                    ids = [hit[0] for hit in query['hits']]
                    if any(i < 0 or i >= arms[arm_name]['rows'] for i in ids):
                        raise ValueError(f'{arm_name} returned an out-of-range result ID')
                    if any(x >= y for x, y in zip(ids, ids[1:])):
                        raise ValueError(f'{arm_name} result IDs are not unique and sorted')
                    if any(not math.isfinite(hit[1]) or not 0.0 <= hit[1] <= 1.0
                           for hit in query['hits']):
                        raise ValueError(f'{arm_name} returned an invalid similarity')
                if b['hits'] != c['hits']:
                    mismatches.append({'block': block_id, 'threshold': threshold,
                                       'position': position, 'kind': 'source_results_differ'})
                b_ids = [h[0] for h in b['hits']]
                f_ids = [h[0] for h in f['hits']]
                if b_ids != f_ids:
                    mismatches.append({'block': block_id, 'threshold': threshold,
                                       'position': position, 'kind': 'fpsim2_ids_differ',
                                       'base_count': len(b_ids), 'fpsim2_count': len(f_ids)})
                else:
                    for bh, fh in zip(b['hits'], f['hits']):
                        delta = abs(bh[1] - fh[1])
                        max_error = max(max_error, delta)
                        if delta > a.score_tolerance:
                            mismatches.append({'block': block_id, 'threshold': threshold,
                                               'position': position, 'kind': 'score_difference',
                                               'id': bh[0], 'absolute_error': delta})
                comparisons += 1
                timing.setdefault(threshold, []).append((b['time_ns'], c['time_ns'], f['time_ns']))
        baseline_top = sorted(arms['base']['records']['top10'], key=lambda q: q['position'])
        candidate_top = sorted(arms['candidate']['records']['top10'], key=lambda q: q['position'])
        if (tuple(q['position'] for q in baseline_top) != expected_positions
                or tuple(q['position'] for q in candidate_top) != expected_positions
                or tuple(q['cid'] for q in baseline_top) != expected_cids
                or tuple(q['cid'] for q in candidate_top) != expected_cids):
            raise ValueError(f'top10 query coverage differs in block {block_id}')
        for b, c in zip(baseline_top, candidate_top, strict=True):
            for arm_name, query in (('base', b), ('candidate', c)):
                if type(query['time_ns']) is not int or query['time_ns'] <= 0:
                    raise ValueError(f'{arm_name} returned an invalid top10 timing')
                hits = query['hits']
                ids = [hit[0] for hit in hits]
                if len(hits) > 10 or len(ids) != len(set(ids)) or any(i < 0 or i >= arms[arm_name]['rows'] for i in ids):
                    raise ValueError(f'{arm_name} returned invalid top10 IDs')
                if any(not math.isfinite(hit[1]) or not 0.0 <= hit[1] <= 1.0 for hit in hits):
                    raise ValueError(f'{arm_name} returned an invalid top10 similarity')
                if hits != sorted(hits, key=lambda hit: (-hit[1], hit[0])):
                    raise ValueError(f'{arm_name} returned top10 hits out of rank order')
            if b['position'] != c['position'] or b['hits'] != c['hits']:
                mismatches.append({'block': block_id, 'position': b['position'],
                                   'kind': 'top10_differ'})
    summary = {}
    for threshold, values in timing.items():
        summary[threshold] = {
            'n': len(values),
            'base_median_ms': statistics.median(x[0] for x in values) / 1e6,
            'candidate_median_ms': statistics.median(x[1] for x in values) / 1e6,
            'fpsim2_median_ms': statistics.median(x[2] for x in values) / 1e6,
            'paired_base_over_candidate': statistics.median(x[0] / x[1] for x in values),
            'paired_fpsim2_over_candidate': statistics.median(x[2] / x[1] for x in values),
        }
    result = {'blocks': len(by_block), 'threshold_query_comparisons': comparisons,
              'score_tolerance': a.score_tolerance, 'max_score_error': max_error,
              'mismatches': mismatches, 'timing': summary}
    a.output.write_text(json.dumps(result, indent=2))
    print(json.dumps({'blocks': len(by_block), 'comparisons': comparisons,
                      'mismatches': len(mismatches), 'max_score_error': max_error}, indent=2))


if __name__ == '__main__':
    main()
