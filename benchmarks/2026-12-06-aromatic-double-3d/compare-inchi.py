"""Compare two generated-input screens using a pinned RDKit reference."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

refpath, basepath, candpath, outpath = map(Path, sys.argv[1:5])
ref, base, cand = [json.loads(p.read_text()) for p in (refpath, basepath, candpath)]
if len(ref) != len(base) or len(ref) != len(cand):
    raise ValueError('input count mismatch')
counts, changed = Counter(), []
for index, (r, b, c) in enumerate(zip(ref, base, cand)):
    if len(r) != 2 or len(b) != 2 or len(c) != 2 or r[0] != b[0] or r[0] != c[0]:
        raise ValueError('input identity mismatch')
    expected, old, new = r[1], b[1], c[1]
    counts['inputs'] += 1
    if expected:
        counts['rdkit_outputs'] += 1
        counts['baseline_match'] += old == expected
        counts['candidate_match'] += new == expected
        counts['improved'] += old != expected and new == expected
        counts['regressed'] += old == expected and new != expected
    if old != new:
        counts['changed'] += 1
        changed.append({'index': index, 'smiles': r[0], 'rdkit': expected, 'baseline': old, 'candidate': new})
result = {'counts': dict(sorted(counts.items())), 'changes': changed,
          'input_sha256': [sha(p) for p in (refpath, basepath, candpath)], 'script_sha256': sha(__file__)}
outpath.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
print(json.dumps(result['counts'], sort_keys=True))
