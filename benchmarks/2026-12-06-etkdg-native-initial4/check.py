#!/usr/bin/env python3
"""Validate the archived initial-4D diagnostic and its fixed inputs."""
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    result = json.loads((HERE / 'comparison.json').read_bytes())
    source_raw = gzip.decompress((HERE / 'source-state.json.gz').read_bytes())
    macro_raw = gzip.decompress((ROOT / 'benchmarks/2026-12-06-etkdg-stereo-trajectory/source-state.json.gz').read_bytes())
    for key, path in [('script_sha256', HERE / 'compare.py'), ('shim_source_sha256', HERE / 'wheel-shim.cpp'),
                      ('source_patch_sha256', HERE / 'source-diagnostic.patch'),
                      ('cases_sha256', ROOT / 'benchmarks/2026-12-04-etkdg-macos-wheel-cases.json'),
                      ('macro_cases_sha256', ROOT / 'benchmarks/2026-12-06-etkdg-stereo-trajectory/cases.json')]:
        assert result[key] == sha(path.read_bytes()), key
    assert result['source_state_sha256'] == sha(source_raw)
    assert result['macro_source_sha256'] == sha(macro_raw)
    source = json.loads(source_raw)
    counts = Counter(row['status'] for row in source)
    assert len(source) == 492 and counts == {'no_chiral_sets': 445, 'initial_failed': 33, 'ok': 14}
    rows = result['rows']
    assert len(rows) == 49 and len({(r['group'], r['index']) for r in rows}) == 49
    assert Counter(r['group'] for r in rows) == {'druglike': 47, 'macrocycles': 2}
    assert sum(r['source_initial_ok'] for r in rows) == 16
    assert all(r['source_initial_ok'] == r['wheel_initial_ok'] == r['given_bounds_public_ok'] == r['public_bounds_public_ok'] for r in rows)
    assert max(r['bounds_max_abs_diff'] for r in rows) < 2e-14
    good = [r for r in rows if r['source_initial_ok']]
    assert len(good) == 16
    assert max(r['source_native_xyz_max_abs_diff'] for r in good) < 4e-14
    assert max(r['source_native_fourth_max_abs_diff'] for r in good) < 2e-14
    assert all(r['given_bounds_native_xyz_max_abs_diff'] == 0 for r in good)
    assert max(r['public_bounds_native_xyz_max_abs_diff'] for r in good) < 2e-14
    print('Archived 4D initial diagnostic OK: 47/47 druglike and 2/2 macrocycle statuses; 16 successful coordinate comparisons')


if __name__ == '__main__':
    main()
