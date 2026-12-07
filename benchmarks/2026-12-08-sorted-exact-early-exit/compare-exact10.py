import json, statistics, sys
rows = json.load(open(sys.argv[1]))
ratios = []
baseline, candidate = [], []
for block in range(3):
    arms = {row['arm']: row for row in rows if row['block'] == block}
    a = {row['position']: row for row in arms['base']['records']['exact10']}
    b = {row['position']: row for row in arms['candidate']['records']['exact10']}
    if len(a) != 10 or a.keys() != b.keys():
        raise ValueError('missing or differing query positions')
    for position in a:
        if a[position]['cid'] != b[position]['cid'] or a[position]['hits'] != b[position]['hits']:
            raise ValueError(f'result mismatch: block {block}, position {position}')
        baseline.append(a[position]['time_ns'])
        candidate.append(b[position]['time_ns'])
        ratios.append(a[position]['time_ns'] / b[position]['time_ns'])
print(json.dumps({'comparisons': len(ratios), 'mismatches': 0,
                  'base_median_ms': statistics.median(baseline)/1e6,
                  'candidate_median_ms': statistics.median(candidate)/1e6,
                  'paired_base_over_candidate': statistics.median(ratios)}, indent=2))
