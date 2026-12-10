"""Real simulation trajectories: chematic ``TrajectoryReader`` vs MDAnalysis
and mdtraj (benchmarks/2026-12-10-trajectory-real-files/PROTOCOL.md).

Usage:
  trajectory_realfile_parity.py run WORKDIR OUT.json
  trajectory_realfile_parity.py rss TOOL PATH FORMAT   (internal: one memory probe)
"""

import json
import math
import os
import platform
import random
import resource
import shutil
import subprocess
import sys
import time

import numpy as np

FILES = {
    "xtc": ["XTC", "XTC_sub_sol", "XTC_MEMPROT", "AUX_EDR_XTC", "RANDOM_WALK", "XTC_multi_frame",
            "COORDINATES_XTC"],
    "trr": ["TRR", "TRR_sub_sol", "TRR_multi_frame", "SURFACE_TRR", "COORDINATES_TRR"],
    "dcd": ["DCD", "DCD2", "DCD_NAMD_GBIS", "DCD_NAMD_TRICLINIC", "DCD_TRICLINIC", "LAMMPSdcd2",
            "waterDCD", "COORDINATES_DCD"],
}
BIG = 256 * 1024 * 1024
SEED = 20261210
RANDOM_READS = 200


def close(a, b):
    """Largest violation of |a-b| <= 1e-4 + 1e-6|b| (<= 0 passes), and max |a-b|."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return math.inf, math.inf
    if a.size == 0:
        return -1.0, 0.0
    d = np.abs(a - b)
    return float(np.max(d - (1e-4 + 1e-6 * np.abs(b)))), float(np.max(d))


def lengths_angles(cell):
    a, b, c = (np.asarray(v, dtype=np.float64) for v in cell)
    la, lb, lc = (float(np.linalg.norm(v)) for v in (a, b, c))
    if min(la, lb, lc) == 0.0:
        return None

    def ang(u, v, lu, lv):
        return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u, v)) / (lu * lv)))))
    return [la, lb, lc, ang(b, c, lb, lc), ang(a, c, la, lc), ang(a, b, la, lb)]


# --- readers: each yields dicts with positions, cell6 (or None), velocities, forces, time, step ---

def chematic_frames(path, fmt, angles="cosines"):
    import chematic
    for f in chematic.TrajectoryReader(path, fmt, dcd_cell_angles=angles):
        yield chematic_view(f)


def chematic_view(f):
    cell = f["cell"]
    return dict(positions=f["positions"], cell6=None if cell is None else lengths_angles(cell),
                velocities=f["velocities"], forces=f["forces"], time=f["time_ps"], step=f["step"])


def mda_frames(path, fmt):
    from MDAnalysis.coordinates.DCD import DCDReader
    from MDAnalysis.coordinates.TRR import TRRReader
    from MDAnalysis.coordinates.XTC import XTCReader
    reader = {"xtc": XTCReader, "trr": TRRReader, "dcd": DCDReader}[fmt](path)
    for ts in reader:
        dims = ts.dimensions
        cell6 = None
        if dims is not None and np.all(dims[:3] > 0):
            cell6 = [float(x) for x in dims]
        yield dict(positions=ts.positions.copy(), cell6=cell6,
                   velocities=ts.velocities.copy() if ts.has_velocities else None,
                   forces=ts.forces.copy() if ts.has_forces else None,
                   time=None if fmt == "dcd" else float(ts.time),
                   step=None if fmt == "dcd" else int(ts.data["step"]))
    reader.close()


def mdtraj_frames(path, fmt):
    from mdtraj.formats import DCDTrajectoryFile, TRRTrajectoryFile, XTCTrajectoryFile
    if fmt == "dcd":
        with DCDTrajectoryFile(path) as f:
            while True:
                xyz, lengths, angles = f.read(n_frames=1)
                if len(xyz) == 0:
                    return
                cell6 = None
                if lengths is not None and np.all(lengths[0] > 0):
                    cell6 = [float(x) for x in lengths[0]] + [float(x) for x in angles[0]]
                yield dict(positions=xyz[0], cell6=cell6, velocities=None, forces=None, time=None, step=None)
    cls = XTCTrajectoryFile if fmt == "xtc" else TRRTrajectoryFile
    with cls(path) as f:
        while True:
            if fmt == "xtc":
                xyz, t, step, box = f.read(n_frames=1)
                vel = frc = None
            else:
                # mdtraj's public read() returns positions only; _read takes
                # the velocity/force flags (what the file stores).
                has_v, has_f = (bool(x) for x in f._check_has_velocities_forces())
                xyz, t, step, box, _lam, vel, frc = f._read(1, None, get_velocities=has_v, get_forces=has_f)
            if len(xyz) == 0:
                return
            cell6 = lengths_angles(box[0] * 10.0) if box is not None else None
            yield dict(positions=xyz[0] * 10.0, cell6=cell6,
                       velocities=None if vel is None else vel[0] * 10.0,
                       forces=None if frc is None else frc[0] / 10.0,
                       time=float(t[0]), step=int(step[0]))


def compare(ours, ref, label):
    """Compare two frame streams; returns a summary dict."""
    worst = dict(positions=0.0, cell_length=0.0, cell_angle=0.0, velocities=0.0, forces=0.0, time=0.0)
    fails = []
    n = 0
    for i, (a, b) in enumerate(zip_strict(ours, ref)):
        if a is None or b is None:
            fails.append(f"frame count differs at {i}")
            break
        n += 1
        v, d = close(a["positions"], b["positions"])
        worst["positions"] = max(worst["positions"], d)
        if v > 0:
            fails.append(f"frame {i} positions {d}")
        for key in ("velocities", "forces"):
            if b[key] is None:
                continue
            if a[key] is None:
                fails.append(f"frame {i} {key} missing")
                continue
            v, d = close(a[key], b[key])
            worst[key] = max(worst[key], d)
            if v > 0:
                fails.append(f"frame {i} {key} {d}")
        if (a["cell6"] is None) != (b["cell6"] is None):
            fails.append(f"frame {i} cell presence {a['cell6']} vs {b['cell6']}")
        elif a["cell6"] is not None:
            v, d = close(a["cell6"][:3], b["cell6"][:3])
            worst["cell_length"] = max(worst["cell_length"], d)
            da = max(abs(x - y) for x, y in zip(a["cell6"][3:], b["cell6"][3:]))
            worst["cell_angle"] = max(worst["cell_angle"], da)
            if v > 0 or da > 1e-3:
                fails.append(f"frame {i} cell {a['cell6']} vs {b['cell6']}")
        if b["time"] is not None:
            dt = abs(a["time"] - b["time"])
            worst["time"] = max(worst["time"], dt)
            if dt > 1e-6:
                fails.append(f"frame {i} time {a['time']} vs {b['time']}")
        if b["step"] is not None and a["step"] != b["step"]:
            fails.append(f"frame {i} step {a['step']} vs {b['step']}")
        if len(fails) > 5:
            break
    return dict(against=label, frames=n, worst=worst, failures=fails[:6], ok=not fails)


def zip_strict(a, b):
    a, b = iter(a), iter(b)
    while True:
        x = next(a, None)
        y = next(b, None)
        if x is None and y is None:
            return
        yield x, y


def indexed_check(path, fmt):
    import chematic
    r = chematic.TrajectoryReader(path, fmt)
    seq = list(r)
    n = len(r)
    picks = list(range(n)) if n <= RANDOM_READS else random.Random(SEED).sample(range(n), RANDOM_READS)
    bad = 0
    for i in picks:
        a, b = r[i], seq[i]
        for key in ("positions", "velocities", "forces", "cell"):
            if (a[key] is None) != (b[key] is None) or (a[key] is not None and not np.array_equal(a[key], b[key])):
                bad += 1
                break
    return dict(frames=n, sequential_frames=len(seq), reads=len(picks), mismatches=bad,
                ok=bad == 0 and n == len(seq))


def comparisons(path, fmt, angles):
    try:
        list(chematic_frames(path, fmt, angles))
        status = "read"
    except Exception as e:  # noqa: BLE001 - recorded
        status = f"refused: {e}"
    results = []
    for name, reader in (("MDAnalysis", mda_frames), ("mdtraj", mdtraj_frames)):
        try:
            ref = list(reader(path, fmt))
        except Exception as e:  # noqa: BLE001 - library refusal is recorded
            results.append(dict(against=name, refused=f"{type(e).__name__}: {e}"[:200], ok=None))
            continue
        if status != "read":
            results.append(dict(against=name, frames=len(ref), ok=False,
                                failures=["chematic refused a file this library reads"]))
            continue
        results.append(compare(chematic_frames(path, fmt, angles), iter(ref), name))
    return status, results


def one_file(path, fmt, label):
    row = dict(file=label, format=fmt, bytes=os.path.getsize(path))
    row["chematic"], row["comparisons"] = comparisons(path, fmt, "cosines")
    row["indexed"] = indexed_check(path, fmt) if row["chematic"] == "read" else None
    row["ok"] = all(r["ok"] is not False for r in row["comparisons"]) and (row["indexed"] or {}).get("ok", False)
    if fmt == "dcd" and not row["ok"]:
        # Recorded beside the default: the VMD / MDAnalysis cell guess.
        status, results = comparisons(path, fmt, "auto")
        row["with_auto_cell"] = dict(chematic=status, comparisons=results)
    return row


def build_big(work, datafiles):
    out = {}
    for fmt, key in (("xtc", "XTC"), ("trr", "TRR")):
        src = getattr(datafiles, key)
        dst = os.path.join(work, f"big.{fmt}")
        with open(dst, "wb") as o:
            data = open(src, "rb").read()
            while o.tell() <= BIG:
                o.write(data)
        out[fmt] = dst
    dst = os.path.join(work, "big.dcd")
    from mdtraj.formats import DCDTrajectoryFile
    with DCDTrajectoryFile(datafiles.DCD) as f:
        xyz, lengths, angles = f.read()
    copies = BIG // xyz.nbytes + 1
    with DCDTrajectoryFile(dst, "w", force_overwrite=True) as w:
        for _ in range(copies):
            w.write(xyz, cell_lengths=lengths, cell_angles=angles)
    out["dcd"] = dst
    return out


def vm(field):
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith(field + ":"):
                return int(line.split()[1])  # kB
    return 0


def rss_probe(tool, path, fmt):
    """Peak RSS growth (MiB) for one sequential pass plus random reads.
    On Linux the peak is reset after the imports (clear_refs 5), so the
    growth is measured from the post-import resident size."""
    linux = os.path.exists("/proc/self/clear_refs")
    if linux:
        with open("/proc/self/clear_refs", "w") as f:
            f.write("5")
        base = vm("VmRSS")
    else:
        base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    n = 0
    if tool == "chematic":
        import chematic
        r = chematic.TrajectoryReader(path, fmt)
        for _ in r:
            n += 1
        t1 = time.perf_counter()
        for i in random.Random(SEED).sample(range(len(r)), min(RANDOM_READS, len(r))):
            r[i]
    elif tool == "MDAnalysis":
        for _ in mda_frames(path, fmt):  # noqa: SIM113
            n += 1
        t1 = time.perf_counter()
    else:
        for _ in mdtraj_frames(path, fmt):
            n += 1
        t1 = time.perf_counter()
    if linux:
        growth_kib = vm("VmHWM") - base
    else:
        scale = 1 / 1024 if sys.platform == "darwin" else 1
        growth_kib = (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - base) * scale
    print(json.dumps(dict(tool=tool, frames=n, sequential_s=round(t1 - t0, 3),
                          rss_growth_mib=round(growth_kib / 1024, 1))))


def main():
    if sys.argv[1] == "rss":
        # Import first so the baseline includes the libraries.
        import chematic  # noqa: F401
        import MDAnalysis  # noqa: F401
        import mdtraj  # noqa: F401
        rss_probe(sys.argv[2], sys.argv[3], sys.argv[4])
        return
    work, out_path = sys.argv[2], sys.argv[3]
    import chematic
    import MDAnalysis
    import MDAnalysisTests
    import MDAnalysisTests.datafiles as datafiles
    import mdtraj
    os.makedirs(work, exist_ok=True)
    rows = []
    for fmt, keys in FILES.items():
        for key in keys:
            src = getattr(datafiles, key)
            # Copy so MDAnalysis offset caches do not touch site-packages.
            path = os.path.join(work, os.path.basename(src))
            shutil.copyfile(src, path)
            rows.append(one_file(path, fmt, os.path.basename(src)))
            print(json.dumps({k: rows[-1][k] for k in ("file", "ok", "chematic")}), flush=True)
    empty = {}
    for name, fn in (("chematic", chematic_frames), ("MDAnalysis", mda_frames), ("mdtraj", mdtraj_frames)):
        try:
            empty[name] = f"{len(list(fn(datafiles.DCD_empty, 'dcd')))} frames"
        except Exception as e:  # noqa: BLE001
            empty[name] = f"refused: {type(e).__name__}"
    big_rows = []
    for fmt, path in build_big(work, datafiles).items():
        row = one_file(path, fmt, os.path.basename(path))
        probes = []
        for tool in ("chematic", "MDAnalysis", "mdtraj"):
            p = subprocess.run([sys.executable, __file__, "rss", tool, path, fmt], capture_output=True, text=True)
            # VMD's dcdplugin (inside mdtraj) prints to stdout; take the JSON line.
            lines = [ln for ln in p.stdout.splitlines() if ln.startswith("{")]
            probes.append(json.loads(lines[-1]) if p.returncode == 0 and lines
                          else dict(tool=tool, error=p.stderr[-300:]))
        row["memory_and_time"] = probes
        ours = next(p for p in probes if p["tool"] == "chematic")
        row["ok"] = row["ok"] and ours.get("rss_growth_mib", math.inf) <= 100
        big_rows.append(row)
        print(json.dumps({k: row[k] for k in ("file", "ok", "bytes")}), flush=True)
        os.remove(path)
    result = dict(
        protocol="benchmarks/2026-12-10-trajectory-real-files/PROTOCOL.md",
        versions=dict(chematic=chematic.__version__, MDAnalysis=MDAnalysis.__version__,
                      MDAnalysisTests=MDAnalysisTests.__version__, mdtraj=mdtraj.__version__,
                      numpy=np.__version__, python=platform.python_version()),
        host=platform.platform(),
        files=rows, empty_dcd=empty, big=big_rows,
        passed=all(r["ok"] for r in rows + big_rows),
    )
    with open(out_path, "w") as f:
        json.dump(result, f, indent=1)
    print(json.dumps(dict(passed=result["passed"], files=len(rows), big=len(big_rows))))


if __name__ == "__main__":
    main()
