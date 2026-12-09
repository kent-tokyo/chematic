#!/usr/bin/env python3
"""Reference reader for bench_trajectory_scale.py (MDAnalysis or mdtraj)."""
import sys, random, glob, os, json, time
fmt, path, mode = sys.argv[1:4]
lib = sys.argv[4]
for f in glob.glob(os.path.join(os.path.dirname(path), '.' + os.path.basename(path) + '*offsets*')):
    os.remove(f)
t0 = time.perf_counter()
if lib == 'mdanalysis':
    from MDAnalysis.coordinates import XTC, TRR, DCD
    R = {'xtc': XTC.XTCReader, 'trr': TRR.TRRReader, 'dcd': DCD.DCDReader}[fmt]
    t0 = time.perf_counter()
    r = R(path)
    opened = time.perf_counter() - t0
    s = 0.
    if mode == 'read':
        for ts in r:
            s += float(ts.positions[-1][0])
        print(json.dumps({'frames': r.n_frames, 'checksum': round(s, 3)}))
    else:
        rng = random.Random(12345)
        t1 = time.perf_counter()
        for _ in range(int(sys.argv[5])):
            s += float(r[rng.randrange(r.n_frames)].positions[0][0])
        print(json.dumps({'index_seconds': opened, 'random_read_seconds': time.perf_counter() - t1}))
else:
    import mdtraj.formats as F
    cls = {'xtc': F.XTCTrajectoryFile, 'trr': F.TRRTrajectoryFile, 'dcd': F.DCDTrajectoryFile}[fmt]
    n = 0; s = 0.
    with cls(path) as f:
        while True:
            chunk = f.read(n_frames=20)
            xyz = chunk[0]
            if len(xyz) == 0:
                break
            n += len(xyz); s += float(xyz[:, -1, 0].sum())
    print(json.dumps({'frames': n, 'checksum': round(s, 3)}))
