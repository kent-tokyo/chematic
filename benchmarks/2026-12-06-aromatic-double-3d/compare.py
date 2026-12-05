"""Pair same-source seeded embedding probes and report graph and coordinate changes."""
import hashlib
import json
import math
import random
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

base_path, cand_path, out_path = map(Path, sys.argv[1:4])
a, b = [json.loads(p.read_text()) for p in (base_path, cand_path)]
if a['source'] != 'baseline' or b['source'] != 'candidate' or a['corpus_sha256'] != sha(CORPUS) or b['corpus_sha256'] != sha(CORPUS):
    raise ValueError('input provenance mismatch')
lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
first = random.Random(7).sample(lines, 500)
second = random.Random(19).sample([x for x in lines if x not in set(first)], 500)
expected = first + second
if len(a['rows']) != 1000 or len(b['rows']) != 1000:
    raise ValueError('expected both complete samples')
counts, changed = Counter(), []
for i, (smiles, old, new) in enumerate(zip(expected, a['rows'], b['rows'])):
    if (old['index'], old['s']) != (i, smiles) or (new['index'], new['s']) != (i, smiles):
        raise ValueError('sample identity mismatch')
    counts['inputs'] += 1
    old_error, new_error = old['error'], new['error']
    if old_error or new_error:
        counts['baseline_errors'] += bool(old_error)
        counts['candidate_errors'] += bool(new_error)
        if old_error != new_error:
            changed.append({'index': i, 'reason': 'error_changed', 'baseline': old_error, 'candidate': new_error})
        continue
    counts['paired_success'] += 1
    if old['atoms'] != new['atoms'] or old['bonds'] != new['bonds']:
        changed.append({'index': i, 'reason': 'graph_changed'})
        continue
    counts['same_indexed_graph'] += 1
    x, y = old['coordinates'], new['coordinates']
    if len(x) != len(old['atoms']) or len(y) != len(x) or any(len(p) != 3 for p in x+y):
        raise ValueError('bad coordinate dimensions')
    if not all(math.isfinite(v) for point in x+y for v in point):
        raise ValueError('non-finite coordinate')
    maximum = max((abs(l-r) for p, q in zip(x,y) for l, r in zip(p,q)), default=0.0)
    if maximum == 0:
        counts['identical_coordinates'] += 1
    else:
        changed.append({'index': i, 'reason': 'coordinate_changed', 'max_abs_delta_A': maximum})
counts['changed_records'] = len(changed)
result = {'counts': dict(sorted(counts.items())), 'changes': changed,
          'inputs': {'baseline_sha256': sha(base_path), 'candidate_sha256': sha(cand_path),
                     'corpus_sha256': sha(CORPUS)}, 'compare_script_sha256': sha(__file__)}
out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
print(json.dumps(result['counts'], sort_keys=True))
