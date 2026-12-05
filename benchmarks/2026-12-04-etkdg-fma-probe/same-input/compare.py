"""Compare wheel-probe JSONL against the four modes of shared-input-reference.

Pass the JSONL produced by wheel-probe.py and the compiled Rust executable.
"""
import json, subprocess, sys
rows = [json.loads(line) for line in open(sys.argv[1])]
data = ''.join(' '.join([str(r['n'])]+r['bounds']+r['coords'])+'\n' for r in rows)
for mode in range(4):
    lines = subprocess.check_output([sys.argv[2],str(mode)],input=data,text=True).splitlines()
    energy_errors, grad_errors = [], []
    assert len(lines) == len(rows)
    for line in lines:
        fields = line.split()
        idx = int(fields[0]); row = rows[idx]
        grad = list(map(float, fields[2:]))
        assert len(grad) == len(row['gradient'])
        energy_errors.append(abs(float(fields[1])-float(row['energy'])))
        grad_errors.append(max(abs(x-float(y)) for x,y in zip(grad,row['gradient'])))
    print(f'mode {mode}: energy exact {sum(x == 0 for x in energy_errors)}/{len(rows)}, '
          f'gradient exact {sum(x == 0 for x in grad_errors)}/{len(rows)}, '
          f'max errors {max(energy_errors):.17g} / {max(grad_errors):.17g}')
