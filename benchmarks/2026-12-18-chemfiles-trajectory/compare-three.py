"""Compare whole-file positions using independent readers in isolated processes.

Each input runs in its own process because third-party native readers may abort
on corrupt fixtures. This checks positions only; see README for limitations.
"""
import concurrent.futures
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path


def worker(path, result_path):
    import warnings
    import chematic
    import MDAnalysis as mda
    import mdtraj
    import numpy as np
    from MDAnalysis.coordinates.DCD import DCDReader
    from MDAnalysis.coordinates.TRR import TRRReader
    from MDAnalysis.coordinates.XTC import XTCReader
    from mdtraj.formats import DCDTrajectoryFile, TRRTrajectoryFile, XTCTrajectoryFile

    warnings.simplefilter('ignore')
    fmt = path.suffix.lower()[1:]
    result = {'versions': {'chematic': chematic.__version__, 'MDAnalysis': mda.__version__, 'mdtraj': mdtraj.__version__, 'numpy': np.__version__}}
    arrays = {}
    try:
        frames = chematic.read_trajectory(path.read_bytes(), fmt, **({'dcd_cell_angles':'auto'} if fmt == 'dcd' else {}))
        arrays['chematic'] = [np.asarray(frame['positions'], dtype=np.float64) for frame in frames]
        result['chematic'] = {'frames': len(frames)}
    except Exception as exc:
        result['chematic'] = {'error': f'{type(exc).__name__}: {exc}'.replace(str(path), '<file>')}
    try:
        cls = {'xtc': XTCReader, 'trr': TRRReader, 'dcd': DCDReader}[fmt]
        with cls(str(path)) as reader:
            arrays['MDAnalysis'] = [np.array(frame.positions, dtype=np.float64) for frame in reader]
        result['MDAnalysis'] = {'frames': len(arrays['MDAnalysis'])}
    except Exception as exc:
        result['MDAnalysis'] = {'error': f'{type(exc).__name__}: {exc}'.replace(str(path), '<file>')}
    try:
        cls = {'xtc': XTCTrajectoryFile, 'trr': TRRTrajectoryFile, 'dcd': DCDTrajectoryFile}[fmt]
        with cls(str(path)) as reader:
            xyz = reader.read()[0]
        factor = 1.0 if fmt == 'dcd' else 10.0
        arrays['mdtraj'] = [np.asarray(frame, dtype=np.float64) * factor for frame in xyz]
        result['mdtraj'] = {'frames': len(xyz)}
    except Exception as exc:
        result['mdtraj'] = {'error': f'{type(exc).__name__}: {exc}'.replace(str(path), '<file>')}
    if 'chematic' in arrays:
        for other in ['MDAnalysis', 'mdtraj']:
            if other not in arrays:
                continue
            left, right = arrays['chematic'], arrays[other]
            comparison = {'frame_count_match': len(left) == len(right)}
            if comparison['frame_count_match']:
                comparison['shape_match'] = all(a.shape == b.shape for a, b in zip(left, right))
                if comparison['shape_match']:
                    if all(np.isfinite(a).all() and np.isfinite(b).all() for a, b in zip(left, right)):
                        comparison['max_position_error_angstrom'] = max((float(np.max(np.abs(a-b))) for a,b in zip(left,right) if a.size), default=0.0)
                    else:
                        comparison['nonfinite'] = True
            result[other]['comparison'] = comparison
    Path(result_path).write_text(json.dumps(result, allow_nan=False))


def main():
    if sys.argv[1] == '--worker':
        worker(Path(sys.argv[2]), sys.argv[3])
        return
    files = []
    for source in sys.argv[1:]:
        name, root = source.split('=', 1)
        root = Path(root).resolve()
        for p in sorted(root.rglob('*')):
            if p.suffix.lower() in {'.dcd', '.trr', '.xtc'} and 'bad' not in p.parts:
                files.append((name, root, p))
    def compare(entry):
        name, root, path = entry
        row = {'source': name, 'path': str(path.relative_to(root)), 'bytes': path.stat().st_size, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
        with tempfile.TemporaryDirectory(prefix='chematic-three-readers-') as directory:
            output = Path(directory) / 'result.json'
            try:
                proc = subprocess.run([sys.executable, __file__, '--worker', str(path), str(output)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=90, check=False, env=os.environ.copy())
                row['worker_exit'] = proc.returncode
                if output.exists():
                    row.update(json.loads(output.read_text()))
                else:
                    row['worker_error'] = 'worker did not produce a result'
            except subprocess.TimeoutExpired:
                row['worker_error'] = 'timeout after 90 seconds'
        return row
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        rows = list(executor.map(compare, files))
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(), 'dcd_cell_angles':'auto'}, 'rows':rows}, indent=2, allow_nan=False))

if __name__ == '__main__':
    main()
