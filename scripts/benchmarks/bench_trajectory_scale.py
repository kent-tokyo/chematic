#!/usr/bin/env python3
"""Cold- and warm-cache trajectory reads: chematic vs MDAnalysis and mdtraj.

Arguments: BENCH_BINARY PYTHON OUTPUT_JSON DIR. DIR holds big.xtc, big.trr and
big.dcd written by the trajectory_scale_bench example (400 frames, 50,000
atoms). Cold runs evict each file from the page cache with
posix_fadvise(DONTNEED) after fsync; warm runs read the file first.
"""
import json, os, subprocess, sys, statistics, hashlib, platform
B, PY, OUT, DIR = sys.argv[1:5]
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bench_trajectory_scale_reference.py')
FR, AT, READS, REPS = 400, 50000, 200, 5
files = {f: os.path.join(DIR, f'big.{f}') for f in ('xtc', 'trr', 'dcd')}
def evict(path):
    fd = os.open(path, os.O_RDONLY)
    os.fsync(fd); os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED); os.close(fd)
def warm(path):
    with open(path, 'rb') as f:
        while f.read(1 << 24): pass
def run(cmd):
    import time
    t = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=DIR)
    out = p.stdout.read(); _, status, ru = os.wait4(p.pid, 0)
    wall = time.perf_counter() - t
    assert status == 0, cmd
    return dict(wall=wall, maxrss_kb=ru.ru_maxrss, inblock=ru.ru_inblock, out=json.loads(out.decode().strip().splitlines()[-1]))
cmds = {
  ('chematic', 'read'): lambda f, p: [B, 'read', f, p, str(FR), str(AT)],
  ('mdanalysis', 'read'): lambda f, p: [PY, REF, f, p, 'read', 'mdanalysis'],
  ('mdtraj', 'read'): lambda f, p: [PY, REF, f, p, 'read', 'mdtraj'],
  ('chematic', 'seek'): lambda f, p: [B, 'seek', f, p, str(FR), str(AT), str(READS)],
  ('mdanalysis', 'seek'): lambda f, p: [PY, REF, f, p, 'seek', 'mdanalysis', str(READS)],
}
rows = []
for fmt, path in files.items():
    for (lib, task), mk in cmds.items():
        for cache in ('cold', 'warm'):
            runs = []
            for _ in range(REPS):
                evict(path) if cache == 'cold' else warm(path)
                runs.append(run(mk(fmt, path)))
            row = dict(format=fmt, library=lib, task=task, cache=cache,
                       median_wall_s=statistics.median(r['wall'] for r in runs),
                       min_wall_s=min(r['wall'] for r in runs), max_wall_s=max(r['wall'] for r in runs),
                       max_rss_kb=max(r['maxrss_kb'] for r in runs),
                       median_inblock=statistics.median(r['inblock'] for r in runs),
                       last_output=runs[-1]['out'])
            if task == 'seek':
                for k in ('index_seconds', 'random_read_seconds'):
                    row['median_' + k] = statistics.median(r['out'][k] for r in runs)
            rows.append(row); print(fmt, lib, task, cache, round(row['median_wall_s'], 3), row['median_inblock'], flush=True)
meta = dict(frames=FR, atoms=AT, random_reads=READS, repetitions=REPS, host=platform.platform(), cpus=os.cpu_count(),
            files={f: dict(bytes=os.path.getsize(p), sha256=hashlib.sha256(open(p, 'rb').read()).hexdigest()) for f, p in files.items()})
json.dump(dict(meta=meta, rows=rows), open(OUT, 'w', encoding='utf-8'), indent=1)
