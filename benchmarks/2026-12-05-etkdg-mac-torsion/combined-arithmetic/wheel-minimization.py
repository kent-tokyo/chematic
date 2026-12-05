"""Pinned macOS arm64 wheel private-ABI experiment; run only in a disposable process."""

import ctypes as c, hashlib, json, os, runpy, sys, tempfile
from pathlib import Path
import rdkit

args = sys.argv
probe = Path(__file__).resolve().parents[3] / "scripts/benchmarks/etkdg_mac_wheel_torsion_probe.py"
with tempfile.TemporaryDirectory() as directory:
    sys.argv = [str(probe), args[1], str(Path(directory) / "energy.json")]
    s = runpy.run_path(str(probe))
sys.argv = args
Vec, Obj, Param = s["Vec"], s["Obj"], s["Param"]
folder = Path(rdkit.__file__).resolve().parent / ".dylibs"
ffpath = folder / "libRDKitForceField.1.dylib"
geompath = folder / "libRDKitRDGeometryLib.1.dylib"
for path, expected in [
    (ffpath, "9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398"),
    (geompath, "0fdb420efabeb3e46c2644ee573382bf10370c50bbd28026d98ddfc46eadb7b1"),
]:
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit("library hash mismatch: " + path.name)
fflib = c.CDLL(str(ffpath))
geom = c.CDLL(str(geompath))
init = getattr(fflib, "_ZN11ForceFields10ForceField10initializeEv")
init.argtypes = [c.c_void_p]
init.restype = None
minimize = getattr(fflib, "_ZN11ForceFields10ForceField8minimizeEjdd")
minimize.argtypes = [c.c_void_p, c.c_uint, c.c_double, c.c_double]
minimize.restype = c.c_int
helper = c.CDLL(os.environ["ETKDG_POINT_VTABLE_DYLIB"])
helper.point_vtable.restype = c.c_void_p
vtable = helper.point_vtable()



class FF(c.Structure):
    _fields_ = [
        ("dim", c.c_uint),
        ("initialized", c.c_bool),
        ("count", c.c_uint),
        ("dist", c.c_void_p),
        ("dirty", c.c_bool),
        ("positions", Vec),
        ("contribs", Vec),
        ("fixed", Vec),
        ("matsize", c.c_uint),
    ]


class Point(c.Structure):
    _fields_ = [
        ("vptr", c.c_void_p),
        ("x", c.c_double),
        ("y", c.c_double),
        ("z", c.c_double),
    ]


class Shared(c.Structure):
    _fields_ = [("ptr", c.c_void_p), ("control", c.c_void_p)]


def vector(arr):
    p = c.addressof(arr)
    return Vec(p, p + c.sizeof(arr), p + c.sizeof(arr))


def solve(row, n):
    # Fabricated C++ objects refer to Python-owned buffers and are intentionally
    # not destroyed; the C++ force-field distance matrix leaks until process exit.
    # These layouts and symbols are private and this is not a supported API.
    coords = row["coords"]
    terms = row["terms"]
    natom = len(coords) // 3
    points = (Point * natom)(
        *(Point(vtable, *coords[3 * i : 3 * i + 3]) for i in range(natom))
    )
    ptrs = (c.c_void_p * natom)(*(c.addressof(points[i]) for i in range(natom)))
    ff = FF()
    ff.dim = 3
    ff.positions = vector(ptrs)
    torsion = Obj()
    s["ctor"](c.byref(torsion), c.byref(ff))
    hold = []
    entries = []
    for t in terms:
        vals = (c.c_double * 6)(*t["V"])
        signs = (c.c_int * 6)(*t["signs"])
        hold.extend([vals, signs])
        entries.append(Param(*t["atomIndices"], vector(vals), vector(signs)))
    params = (Param * len(entries))(*entries)
    torsion.begin = c.addressof(params)
    torsion.end = torsion.begin + c.sizeof(params)
    torsion.cap = torsion.end
    contrib = (Shared * 1)(Shared(c.addressof(torsion), None))
    ff.contribs = vector(contrib)
    init(c.byref(ff))
    assert ff.initialized and ff.count == natom
    status = minimize(c.byref(ff), n, 1e-3, 1e-6)
    return {"status": status, "coords": [v for p in points for v in (p.x, p.y, p.z)]}


rows = json.load(open(args[1]))["cases"]
result = []
for row in rows:
    for n in (1, 2, 4, 8, 9, 10, 11, 12, 13, 14, 15, 16, 32):
        result.append(
            {
                "index": row["index"],
                "seed": row["seed"],
                "iterations": n,
                **solve(row, n),
            }
        )
json.dump(result, open(args[2], "w"), allow_nan=False)
print("minimization probes", len(result))
