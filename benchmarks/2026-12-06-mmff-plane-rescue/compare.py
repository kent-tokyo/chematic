"""Pair recorded runs without discarding failures or nonconverged cases."""
import collections
import json
import sys
from pathlib import Path

baseline, candidate = (json.loads(Path(p).read_text()) for p in sys.argv[1:3])
for key in ('manifest_sha256', 'coordinates_sha256', 'script_sha256', 'python', 'platform', 'rdkit', 'max_iterations'):
    if baseline[key] != candidate[key]:
        raise ValueError(f'runs differ in {key}')
a, b = baseline['rows'], candidate['rows']
if len(a) != len(b) or any(x['index'] != y['index'] for x, y in zip(a, b)):
    raise ValueError('rows not aligned')
counts = collections.Counter()
differences = []
for x, y in zip(a, b):
    counts['selected'] += 1
    if 'status' not in x or 'status' not in y:
        counts['not_paired'] += 1
        if x.get('error', x.get('excluded')) != y.get('error', y.get('excluded')):
            differences.append({'index': x['index'], 'baseline': x, 'candidate': y})
        continue
    counts['paired'] += 1
    counts[f'status_{x["status"]}_{y["status"]}'] += 1
    delta = y['final_energy'] - x['final_energy']
    counts['lower'] += delta < -1e-6
    counts['higher'] += delta > 1e-6
    counts['within'] += abs(delta) <= 1e-6
    for name, row in [('baseline', x), ('candidate', y)]:
        for kind, initial, final in zip(('atom', 'bond'), row['initial_stereo_errors'], row['final_stereo_errors']):
            counts[f'{name}_initial_{kind}_errors'] += len(initial)
            counts[f'{name}_final_{kind}_errors'] += len(final)
            counts[f'{name}_new_{kind}_errors'] += len(set(final) - set(initial))
    if x['status'] != y['status'] or abs(delta) > 1e-6 or x['final_stereo_errors'] != y['final_stereo_errors']:
        differences.append({'index': x['index'], 'status': [x['status'], y['status']],
                            'energy': [x['final_energy'], y['final_energy']],
                            'max_gradient': [x['max_gradient'], y['max_gradient']],
                            'final_stereo_errors': [x['final_stereo_errors'], y['final_stereo_errors']]})
print(json.dumps({'counts': counts, 'differences': differences}, indent=2))
