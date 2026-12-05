"""Validate stored source, wheel-assisted and public-API observations."""
import gzip
import json
from pathlib import Path

root = Path(__file__).resolve().parent

def read(name):
    with gzip.open(root / name, 'rt') as f:
        return json.load(f)

def maxdiff(a, b):
    assert len(a) == len(b)
    return max(abs(x-y) for x, y in zip(a, b))

states = {r['index']: r for r in read('source-state.json.gz')}
initials = {r['index']: r for r in read('rdkit-initial.json.gz')}
wheel = read('wheel-iterations.json.gz')
source = read('source-iterations.json.gz')
assert set(states) == set(initials) == {8, 339}
assert len(wheel) == len(source) == 10
for index in (8, 339):
    s, r = states[index], initials[index]
    xyz = [s['initial'][4*i+k] for i in range(s['n']) for k in range(3)]
    bd = maxdiff(s['bounds'], r['bounds'])
    pd = maxdiff(xyz, r['xyz'])
    assert bd < 1e-13 and pd < 1e-12
    print(f'{index}: bounds delta {bd:.4g}, public initial XYZ delta {pd:.4g}')
for a, b in zip(wheel, source):
    assert (a['index'], a['iterations']) == (b['index'], b['iterations'])
    assert a['status'] == b['status']
    state = states[a['index']]
    de = abs(a['energy'] - state['energy'])
    dg = maxdiff(a['gradient'], state['gradient'])
    assert de < 1e-9 and dg < 1e-10
    delta = maxdiff(a['coords'], b['coords'])
    if a['iterations'] == 10:
        assert delta < 1e-10
    if a['iterations'] == 400:
        assert 0.01 < delta < 1.0
        assert b['coords'] == state['after_400']
        assert b['status'] == state['status']
    print(f"{a['index']} limit {a['iterations']}: max delta {delta:.9g}, status {a['status']}")
