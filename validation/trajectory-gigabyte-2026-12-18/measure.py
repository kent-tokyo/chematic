"""Measure DCD sequential reads in separate processes using wait4 peak RSS."""
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

if len(sys.argv) > 1 and sys.argv[1] == 'chemfiles-worker':
    import chemfiles
    path = sys.argv[2]
    with chemfiles.Trajectory(path) as trajectory:
        n = trajectory.nsteps
        checksum = sum(float(trajectory.read().positions[-1][0]) for _ in range(n))
    print(json.dumps({'frames': n, 'checksum': round(checksum, 3), 'version': chemfiles.__version__}))
    raise SystemExit

binary = Path(sys.argv[1]).resolve()
small = Path(sys.argv[2]).resolve()
large = Path(sys.argv[3]).resolve()
atoms = 100000


def measure(command):
    start = time.perf_counter()
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    # Each worker produces only one short JSON line. wait4 provides child RSS.
    _, status, usage = os.wait4(process.pid, 0)
    output = process.stdout.read().decode()
    error = process.stderr.read().decode()
    if status != 0:
        raise RuntimeError(f'{command} exited {status}: {error}')
    return {'seconds':time.perf_counter()-start,
            'max_rss_bytes': usage.ru_maxrss if sys.platform == 'darwin' else usage.ru_maxrss * 1024,
            'output': json.loads(output)}


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

files = []
for path, frames in [(small,90), (large,900)]:
    row = {'path': path.name, 'bytes': path.stat().st_size, 'sha256': sha(path), 'frames_expected':frames}
    row['chematic'] = [measure([str(binary), 'read', 'dcd', str(path), str(frames), str(atoms)]) for _ in range(3)]
    row['chemfiles'] = [measure([sys.executable, str(Path(__file__).resolve()), 'chemfiles-worker', str(path)])]
    for run in row['chematic'] + row['chemfiles']:
        if run['output']['frames'] != frames: raise ValueError('frame count mismatch')
    row['checksum_spread'] = max(x['output']['checksum'] for x in row['chematic']+row['chemfiles']) - min(x['output']['checksum'] for x in row['chematic']+row['chemfiles'])
    files.append(row)
print(json.dumps({'platform':platform.platform(),'python':sys.version,'atoms':atoms,'files':files}, indent=2))
