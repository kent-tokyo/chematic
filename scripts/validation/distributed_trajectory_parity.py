"""XTC / TRR / DCD through the distributed artifacts: Python wheel
(``read_trajectory`` / ``write_trajectory``), CLI (``trajectory-convert``) and
WASM package (``read_trajectory_json`` / ``write_trajectory``).

1. Reading: every MDAnalysis-written fixture in
   ``crates/chematic-trajectory/tests/fixtures`` is read by all three; frames
   must agree (positions, cell, velocities, forces, step, time) within 1e-9
   (exact agreement is counted), and TRR/DCD positions must match the
   MDAnalysis values stored with the fixtures within 1e-5 Å.
2. Writing: synthetic frames (12 atoms, 3 frames, cell; TRR also velocities
   and forces) are written by each surface; the files must be byte-identical
   and read back by every surface to the input within the format's precision
   (XTC 0.001 nm quantization; TRR and DCD f32), forces in kJ/(mol Å).

Usage: distributed_trajectory_parity.py --cli PATH --wasm-pkg DIR --output OUT.json
"""

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import chematic

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "crates/chematic-trajectory/tests/fixtures"
HERE = Path(__file__).resolve().parent
KEYS = ("positions", "velocities", "forces", "cell")


def py_read(path, fmt):
    return chematic.read_trajectory(Path(path).read_bytes(), fmt)


def cli_read(cli, path, fmt):
    command = [cli, "trajectory-convert", "--input-format", fmt, "--output-format", "json",
               "-i", str(path)]
    if fmt == "trr":
        # This parity lane compares common frames, which omit native TRR fields.
        command.append("--allow-metadata-loss")
    out = subprocess.run(command, capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def wasm_read(pkg, path, fmt):
    out = subprocess.run(["node", str(HERE / "trajectory_wasm_io.cjs"), pkg, "read", str(path), fmt],
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def max_dev(a, b):
    """Largest difference between two frame lists, or inf when shapes differ."""
    if len(a) != len(b):
        return math.inf
    dev = 0.0
    for fa, fb in zip(a, b):
        if not isinstance(fa.get("positions"), list) or not isinstance(fb.get("positions"), list):
            return math.inf
        for frame in (fa, fb):
            for key in ("velocities", "forces"):
                if frame.get(key) is not None and len(frame[key]) != len(frame["positions"]):
                    return math.inf
        if (fa.get("step"), fa.get("time_ps")) != (fb.get("step"), fb.get("time_ps")):
            return math.inf
        if fa.get("time_ps") is not None and not math.isfinite(fa["time_ps"]):
            return math.inf
        for key in KEYS:
            x, y = fa.get(key), fb.get(key)
            if (x is None) != (y is None):
                return math.inf
            if x is None:
                continue
            if len(x) != len(y) or (key == "cell" and len(x) != 3):
                return math.inf
            for r, s in zip(x, y):
                if len(r) != 3 or len(s) != 3:
                    return math.inf
                for p, q in zip(r, s):
                    if not math.isfinite(p) or not math.isfinite(q):
                        return math.inf
                    dev = max(dev, abs(p - q))
    return dev


def synthetic(with_dynamics):
    return [{
        "positions": [[i * 1.5 + 0.37 * k, 0.25 * i - 0.1 * k, math.sin(i) + k] for i in range(12)],
        "velocities": [[0.5, -0.25, 1.0 + i] for i in range(12)] if with_dynamics else None,
        "forces": [[10.0 * i, -20.0, 0.5] for i in range(12)] if with_dynamics else None,
        "cell": [[30.0, 0.0, 0.0], [0.0, 32.0, 0.0], [0.0, 0.0, 35.0]],
        "time_ps": 2.0 * k,
        "step": 1000 * k,
    } for k in range(3)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cli", required=True)
    ap.add_argument("--wasm-pkg", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    oracle = json.loads((FIX / "mda-3frames.json").read_text())
    reading, ok = [], True
    for path in sorted(FIX.glob("mda-*.*")):
        fmt = path.suffix[1:]
        if fmt not in ("xtc", "trr", "dcd"):
            continue
        p, c, w = py_read(path, fmt), cli_read(args.cli, path, fmt), wasm_read(args.wasm_pkg, path, fmt)
        if not p:
            raise ValueError(f"{path.name} produced no frames")
        row = {"file": path.name, "frames": len(p), "cli_dev": max_dev(p, c), "wasm_dev": max_dev(p, w),
               "exact": p == c == w}
        if fmt in oracle:
            positions = [{"positions": frame["positions"]} for frame in p]
            reference = [{"positions": frame["positions"]} for frame in oracle[fmt]]
            row["mdanalysis_dev"] = max_dev(positions, reference)
            ok &= row["mdanalysis_dev"] <= 1e-5
        ok &= row["cli_dev"] <= 1e-9 and row["wasm_dev"] <= 1e-9
        reading.append(row)

    formats = {Path(row["file"]).suffix[1:] for row in reading}
    if formats != {"xtc", "trr", "dcd"}:
        raise ValueError(f"missing trajectory fixture formats: {sorted({'xtc', 'trr', 'dcd'} - formats)}")

    writing = []
    tol = {"xtc": 0.006, "trr": 1e-4, "dcd": 1e-4}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for fmt in ("xtc", "trr", "dcd"):
            frames = synthetic(fmt == "trr")
            src = tmp / f"in-{fmt}.json"
            src.write_text(json.dumps(frames))
            files = {"python": tmp / f"py.{fmt}", "cli": tmp / f"cli.{fmt}", "wasm": tmp / f"wasm.{fmt}"}
            files["python"].write_bytes(chematic.write_trajectory(frames, fmt))
            cli_command = [args.cli, "trajectory-convert", "--input-format", "json",
                           "--output-format", fmt, "-i", str(src), "-o", str(files["cli"])]
            if fmt == "dcd":
                # The expected round trip below already accounts for these omissions.
                cli_command.append("--allow-metadata-loss")
            subprocess.run(cli_command, check=True)
            subprocess.run(["node", str(HERE / "trajectory_wasm_io.cjs"), args.wasm_pkg, "write", str(src), fmt,
                            str(files["wasm"])], check=True)
            blobs = {k: v.read_bytes() for k, v in files.items()}
            identical = len(set(blobs.values())) == 1
            back = py_read(files["python"], fmt)
            expected = frames
            if fmt == "dcd":  # DCD stores no step or time per frame
                expected = [{**f, "step": None, "time_ps": None} for f in frames]
            dev = max_dev(expected, back)
            cross = max(max_dev(back, cli_read(args.cli, files["python"], fmt)),
                        max_dev(back, wasm_read(args.wasm_pkg, files["python"], fmt)))
            writing.append({"format": fmt, "bytes_identical": identical, "roundtrip_dev": dev,
                            "cross_read_dev": cross, "tolerance": tol[fmt]})
            ok &= identical and dev <= tol[fmt] and cross <= 1e-9

    summary = {"chematic": chematic.__version__, "pass": ok, "reading": reading, "writing": writing}
    Path(args.output).write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
