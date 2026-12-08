#!/usr/bin/env python3
"""Post-hoc macOS child peak-RSS measurement for the fixed OpenBind jobs."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import signal
import sys
import tempfile
import time
import zipfile

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'
ITERATIONS = ROOT / 'validation/results/openbind-3d-2026-12-09/posthoc-1000.json'
WHEEL_SHA = 'daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify_wheel(wheel, site):
    if sha(wheel.read_bytes()) != WHEEL_SHA:
        raise ValueError('published wheel hash mismatch')
    count = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if name.endswith('/') or name.endswith('.dist-info/RECORD'):
                continue
            path = site / name
            if not path.is_file() or path.read_bytes() != archive.read(name):
                raise ValueError(f'installed wheel mismatch: {name}')
            count += 1
    return count


def worker(kind, job):
    path = ROOT / 'scripts/benchmarks/bench_published_3d_unseen.py'
    spec = importlib.util.spec_from_file_location('bench', path)
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    bench.ITERS = 1000
    result = bench.worker(kind, json.loads(job.read_text(encoding='utf-8')))
    return {'version': result['version'], 'conformers': len(result['embedded']),
            'nonconverged': sum(s != 0 for s in result.get('opt_status', []))}


def measure(kind, job, site, timeout):
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        start = time.monotonic()
        pid = os.fork()
        if pid == 0:
            os.dup2(stdout.fileno(), 1)
            os.dup2(stderr.fileno(), 2)
            env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
            os.execve(sys.executable, [sys.executable, '-s', __file__, '--worker', kind,
                                       '--job', str(job)], env)
        timed_out = False
        while True:
            found, status, usage = os.wait4(pid, os.WNOHANG)
            if found:
                break
            if time.monotonic() - start > timeout:
                timed_out = True
                os.kill(pid, signal.SIGKILL)
                _, status, usage = os.wait4(pid, 0)
                break
            time.sleep(0.01)
        elapsed = time.monotonic() - start
        stderr.seek(0)
        if timed_out:
            return {'outcome': 'timeout', 'wall_seconds': elapsed, 'max_rss_bytes': usage.ru_maxrss}
        if os.waitstatus_to_exitcode(status):
            return {'outcome': 'error', 'wall_seconds': elapsed, 'max_rss_bytes': usage.ru_maxrss,
                    'error': stderr.read().decode('utf-8', errors='replace')[-500:]}
        stdout.seek(0)
        result = json.loads(stdout.read())
        result.update(outcome='ok', wall_seconds=elapsed, max_rss_bytes=usage.ru_maxrss)
        return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--worker', choices=('chematic', 'rdkit'))
    ap.add_argument('--job', type=Path)
    ap.add_argument('--wheel', type=Path)
    ap.add_argument('--chematic-site', type=Path)
    ap.add_argument('--rdkit-site', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, args.job)))
        return
    if any(x is None for x in (args.wheel, args.chematic_site, args.rdkit_site, args.output)):
        ap.error('wheel, both sites and output are required')
    if platform.system() != 'Darwin':
        raise SystemExit('macOS is required for these ru_maxrss byte units')
    verified = verify_wheel(args.wheel, args.chematic_site)
    baseline_bytes = BASELINE.read_bytes()
    baseline = json.loads(baseline_bytes)
    iterations = json.loads(ITERATIONS.read_bytes())
    if iterations['baseline_sha256'] != sha(baseline_bytes) or len(baseline['rows']) != 76:
        raise ValueError('baseline mismatch')
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-rss-') as temp:
        job = Path(temp) / 'job.json'
        for row in baseline['rows']:
            job.write_text(json.dumps({'smiles': row['scored_smiles'], 'confs': 5}), encoding='utf-8')
            out = {'source': row['source'], 'arms': {}}
            arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
            if len(rows) % 2:
                arms.reverse()
            for name, site in arms:
                kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                out['arms'][name] = measure(kind, job, site, 45)
            rows.append(out)
            if len(rows) % 10 == 0:
                print(f'{len(rows)} / 76 RSS records', flush=True)
    report = {'scope': 'post-hoc full worker process RSS; includes Python imports, embedding, 1000-step MMFF, UFF and pruning',
              'baseline_sha256': sha(baseline_bytes), 'iterations_report_sha256': sha(ITERATIONS.read_bytes()),
              'driver_sha256': sha(Path(__file__).read_bytes()),
              'scorer_sha256': sha((ROOT / 'scripts/benchmarks/bench_published_3d_unseen.py').read_bytes()),
              'wheel_sha256': WHEEL_SHA, 'wheel_files_verified': verified,
              'platform': platform.platform(), 'python': sys.version.split()[0], 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
