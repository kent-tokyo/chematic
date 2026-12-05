"""Expand recorded inputs for the hash-pinned wheel and diagnostic Rust test."""
import gzip
import json
import sys
from pathlib import Path

selected = [3, 29, 149, 82, 136, 84, 80, 233, 71, 53, 245, 246]
source = Path(__file__).with_name('inputs.jsonl.gz')
rows = [json.loads(line) for line in gzip.open(source, 'rt')]
assert len(rows) == 247
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
for name, group in [('all', rows), ('selected', [rows[i] for i in selected])]:
    with (out / f'{name}.jsonl').open('w') as j, (out / f'{name}.txt').open('w') as t:
        for row in group:
            n = row['n']
            assert len(row['bounds']) == n*n and len(row['coords']) == n*4
            j.write(json.dumps(row, separators=(',', ':')) + '\n')
            t.write(' '.join(map(str, [n, *row['bounds'], *row['coords']])) + '\n')
