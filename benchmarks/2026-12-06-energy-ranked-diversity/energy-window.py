"""Compare bounded energy windows on saved exposed v4 candidate poses."""
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRIOR = ROOT / 'benchmarks/2026-12-06-etkdg-v4-platinum-seeds'
HERE = Path(__file__).resolve().parent
INPUTS = {
    'source': (PRIOR / 'candidate.jsonl.gz', '1e5fc935aaaaf7296311e632811bf7214c22699ad7dc1d6c878c5f7cd5124e1a'),
    'scored': (PRIOR / 'comparison.jsonl.gz', '12f626da2d7f40bd01bcfc306a4d942d40e803a1960256cfb2e554c037366b93'),
    'selection': (HERE / 'candidate.json.gz', '5bb05c004278dfb9aa7a5151eaa50aa9bdbd3aeb6d2e51c3f472a3810b584ba1'),
    'reference': (HERE / 'compare.json.gz', '195af2b7b9af74ddc6c033624ee2ec1b94795be87d6685b2866343e8db937c3c'),
}
WINDOWS = (0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(key, jsonl=False):
    path, expected = INPUTS[key]
    compressed = path.read_bytes()
    if sha(compressed) != expected:
        raise ValueError('input hash mismatch: ' + key)
    raw = gzip.decompress(compressed)
    return raw, [json.loads(line) for line in raw.splitlines()] if jsonl else json.loads(raw)


def filter_window(order, energies, limit):
    """Keep supplied sorted indices within an inclusive minimum-energy window."""
    if not order:
        return []
    return [index for index in order if energies[index] - energies[order[0]] <= limit]


def main():
    raw_source, source = load('source', jsonl=True)
    _, scored = load('scored', jsonl=True)
    raw_selection, selected = load('selection')
    _, reference = load('reference')
    if (len(source) != 403 or len(scored) != 403 or len(selected['rows']) != 402
            or len(reference['rows']) != 402 or scored[0]['candidate_sha256'] != sha(raw_source)
            or reference['candidate_sha256'] != sha(raw_selection)
            or selected['candidate_gzip_sha256'] != INPUTS['source'][1]
            or selected['comparison_gzip_sha256'] != INPUTS['scored'][1]):
        raise ValueError('incomplete or mismatched inputs')
    stats = {str(t): Counter() for t in WINDOWS}
    rows = []
    for case, measured, result, oracle in zip(source[1:], scored[1:], selected['rows'], reference['rows']):
        if not (case['index'] == measured['index'] == result['index'] == oracle['index']):
            raise ValueError('case identity mismatch')
        entries, geometry = case['report']['entries'], measured['candidate']
        eligible = [i for i, entry in enumerate(entries) if entry['outcome'] == 'converged'
                    and not geometry[i]['stereo']['inverted'] and not geometry[i]['stereo']['unassigned']]
        if eligible != result['eligible']:
            raise ValueError('eligibility mismatch')
        energies = {i: entries[i]['energy'] for i in eligible}
        if not all(math.isfinite(e) for e in energies.values()):
            raise ValueError('nonfinite energy')
        ordered = sorted(eligible, key=lambda i: (energies[i], i))
        diverse = result['selections']['0.5']
        if (oracle['actual']['0.5'] != diverse or oracle['reference']['0.5'] != diverse
                or result['selections']['0.0'] != ordered
                or (ordered and case['report']['best_index'] != ordered[0])
                or len(set(diverse)) != len(diverse) or not set(diverse).issubset(ordered)
                or diverse != [i for i in ordered if i in set(diverse)]
                or (ordered and (not diverse or diverse[0] != ordered[0]))):
            raise ValueError('inconsistent ranked selection')
        row = {'index': case['index'], 'eligible': eligible, 'windows': {}}
        for window in WINDOWS:
            raw = filter_window(ordered, energies, window)
            pruned = filter_window(diverse, energies, window)
            raw_near = any(geometry[i]['rmsd_A'] <= 1.0 for i in raw)
            pruned_near = any(geometry[i]['rmsd_A'] <= 1.0 for i in pruned)
            c = stats[str(window)]
            c['raw_poses'] += len(raw)
            c['pruned_poses'] += len(pruned)
            c['raw_near_cases'] += raw_near
            c['pruned_near_cases'] += pruned_near
            c['near_lost'] += raw_near and not pruned_near
            c['near_gained'] += pruned_near and not raw_near
            row['windows'][str(window)] = {'raw': raw, 'pruned': pruned,
                                           'raw_near': raw_near, 'pruned_near': pruned_near}
        rows.append(row)
    result = {'input_hashes': {k: v[1] for k, v in INPUTS.items()},
              'script_sha256': sha(Path(__file__).read_bytes()), 'inputs': len(rows),
              'eligible_cases': sum(bool(row['eligible']) for row in rows),
              'threshold_rms_A': 0.5, 'window_units': 'kcal/mol',
              'stats': {k: dict(v) for k,v in stats.items()}, 'rows': rows}
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['stats'], sort_keys=True))


if __name__ == '__main__':
    main()
