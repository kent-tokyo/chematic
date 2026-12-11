#!/usr/bin/env python3
"""Time the three million-row headline workloads (100 SMARTS, Morgan, TPSA).

Runs ``bench_million_{smarts,morgan,tpsa}.py`` for two chematic builds (each
in its own Python interpreter, e.g. this commit and the latest release) and
RDKit, in rotating order, on one host. Each chematic arm must reproduce its
first block's output hash, and the two chematic builds must produce
byte-identical outputs, so a speedup cannot hide a changed result.
"""
import argparse
import json
from pathlib import Path
import statistics
import subprocess
import sys

OPS = ('smarts', 'morgan', 'tpsa')


def run_one(python, op, engine, corpus, patterns, out, limit):
    script = Path(__file__).with_name(f'bench_million_{op}.py')
    cmd = [python, str(script), '--engine', engine, '--corpus', str(corpus),
           '--output', str(out), '--limit', str(limit)]
    if op == 'smarts':
        cmd += ['--patterns', str(patterns)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr[-4000:])
        raise SystemExit(f'{op} {engine} via {python} exited with {proc.returncode}')
    return json.loads(proc.stdout.strip().splitlines()[-1])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--patterns', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--arm', action='append', required=True,
                   help='NAME=PYTHON for a chematic build (repeat)')
    p.add_argument('--rdkit-python', default=sys.executable)
    p.add_argument('--blocks', type=int, default=3)
    p.add_argument('--rdkit-blocks', type=int, default=1)
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    arms = [tuple(x.split('=', 1)) for x in a.arm]
    a.output_dir.mkdir(parents=True, exist_ok=True)
    results = {op: {} for op in OPS}
    for op in OPS:
        for block in range(a.blocks):
            order = arms[block % len(arms):] + arms[:block % len(arms)]
            plan = [(name, py, 'chematic') for name, py in order]
            if block < a.rdkit_blocks:
                plan.append(('rdkit', a.rdkit_python, 'rdkit'))
            for name, py, engine in plan:
                out = a.output_dir / f'{op}-{name}.tsv'
                rec = run_one(py, op, engine, a.corpus, a.patterns, out, a.limit)
                prev = results[op].get(name)
                if prev and prev[0]['output_sha256'] != rec['output_sha256']:
                    raise ValueError(f'{op} {name}: output changed between blocks')
                results[op].setdefault(name, []).append(rec)
                print(f'{op} block {block + 1} {name} {rec["version"]} '
                      f'{rec["timed_ns"] / 1e9:.3f} s', flush=True)
        shas = {name: results[op][name][0]['output_sha256'] for name, _ in arms}
        if len(set(shas.values())) != 1:
            raise ValueError(f'{op}: chematic builds disagree: {shas}')
    summary = {}
    for op in OPS:
        summary[op] = {name: {'version': recs[0]['version'],
                              'median_s': statistics.median(r['timed_ns'] for r in recs) / 1e9,
                              'runs_s': [r['timed_ns'] / 1e9 for r in recs],
                              'success': recs[0]['success'],
                              'output_sha256': recs[0]['output_sha256']}
                       for name, recs in results[op].items()}
    (a.output_dir / 'summary.json').write_text(json.dumps(
        {'input_sha256': results[OPS[0]][arms[0][0]][0]['input_sha256'],
         'platform': results[OPS[0]][arms[0][0]][0]['platform'], 'ops': summary}, indent=2) + '\n')
    lines = ['| workload | ' + ' | '.join(f'{n} ({summary[OPS[0]][n]["version"]})'
                                          for n in summary[OPS[0]]) + ' |',
             '|---|' + '---:|' * len(summary[OPS[0]])]
    for op in OPS:
        lines.append(f'| {op} | ' + ' | '.join(f'{v["median_s"]:.2f} s' for v in summary[op].values()) + ' |')
    print('\n'.join(lines))
    (a.output_dir / 'table.md').write_text('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
