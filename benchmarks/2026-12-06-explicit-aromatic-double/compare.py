"""Pair three runs, preserve differences, and reject mismatched identities."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('rdkit', type=Path)
    p.add_argument('baseline', type=Path)
    p.add_argument('candidate', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    paths = (a.rdkit, a.baseline, a.candidate)
    runs = [json.loads(gzip.decompress(path.read_bytes())) for path in paths]
    ref, base, cand = runs
    if [r['engine'] for r in runs] != ['rdkit', 'chematic', 'chematic']:
        raise ValueError('incorrect engines')
    for key in ('kind', 'input_sha256', 'script_sha256'):
        if len({r[key] for r in runs}) != 1:
            raise ValueError('mismatched ' + key)
    if len({len(r['rows']) for r in runs}) != 1:
        raise ValueError('mismatched input count')
    counts, differences = Counter(), []
    for rows in zip(*(r['rows'] for r in runs)):
        if len({(r['index'], r['smiles']) for r in rows}) != 1:
            raise ValueError('row identity mismatch')
        expected, old, new = [r['inchi'] for r in rows]
        counts['inputs'] += 1
        if expected:
            counts['rdkit_outputs'] += 1
            counts['baseline_match'] += old == expected
            counts['candidate_match'] += new == expected
            counts['improved'] += old != expected and new == expected
            counts['regressed'] += old == expected and new != expected
            counts['candidate_refusals'] += new is None
        if old != new:
            counts['changed'] += 1
            differences.append({'index': rows[0]['index'], 'smiles': rows[0]['smiles'],
                                'rdkit': expected, 'baseline': old, 'candidate': new,
                                'baseline_error': rows[1]['error'], 'candidate_error': rows[2]['error']})
    result = {'kind': ref['kind'], 'counts': dict(sorted(counts.items())), 'differences': differences,
              'inputs': [{'file_sha256': sha(path.read_bytes()),
                          **{k: run[k] for k in ('engine', 'input_sha256', 'script_sha256',
                                                 'library_sha256', 'core_source_sha256', 'platform', 'python')}}
                         for path, run in zip(paths, runs)],
              'compare_script_sha256': sha(Path(__file__).read_bytes())}
    a.output.write_bytes(gzip.compress((json.dumps(result, separators=(',', ':'))+'\n').encode(), mtime=0))
    print(ref['kind'], dict(counts))


if __name__ == '__main__':
    main()
