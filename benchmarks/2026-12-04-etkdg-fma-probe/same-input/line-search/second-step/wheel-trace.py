import ctypes as c, hashlib, json, platform, sys
from pathlib import Path
import rdkit

if not (
    platform.system() == "Darwin"
    and platform.machine() == "arm64"
    and rdkit.__version__ == "2026.09.3"
):
    raise SystemExit("requires macOS arm64 RDKit 2026.09.3")
dir = Path(rdkit.__file__).parent / ".dylibs"
expected = {
    "libRDKitForceField.1.dylib": "9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398",
    "libRDKitRDGeometryLib.1.dylib": "0fdb420efabeb3e46c2644ee573382bf10370c50bbd28026d98ddfc46eadb7b1",
    "libRDKitDistGeometry.1.dylib": "ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c",
}
for n, h in expected.items():
    if hashlib.sha256((dir / n).read_bytes()).hexdigest() != h:
        raise SystemExit(f"library hash mismatch: {n}")
fflib = c.CDLL(str(dir / "libRDKitForceField.1.dylib"))
geom = c.CDLL(str(dir / "libRDKitRDGeometryLib.1.dylib"))
dg = c.CDLL(str(dir / "libRDKitDistGeometry.1.dylib"))
init = getattr(fflib, "_ZN11ForceFields10ForceField10initializeEv")
init.argtypes = [c.c_void_p]
init.restype = None
minimize = getattr(fflib, "_ZN11ForceFields10ForceField8minimizeEjdd")
minimize.argtypes = [c.c_void_p, c.c_uint, c.c_double, c.c_double]
minimize.restype = c.c_int
ctor = getattr(dg, "_ZN8DistGeom21DistViolationContribsC1EPN11ForceFields10ForceFieldE")
ctor.argtypes = [c.c_void_p, c.c_void_p]
ctor.restype = None
energy = getattr(dg, "_ZNK8DistGeom21DistViolationContribs9getEnergyEPd")
energy.argtypes = [c.c_void_p, c.POINTER(c.c_double)]
energy.restype = c.c_double


@c.CFUNCTYPE(c.c_double, c.c_void_p, c.c_uint)
def get_const(ptr, i):
    return c.c_double.from_address(ptr + 8 + 8 * i).value


@c.CFUNCTYPE(c.c_void_p, c.c_void_p, c.c_uint)
def get_mut(ptr, i):
    return ptr + 8 + 8 * i


point_vtable = (c.c_void_p * 10)()
point_vtable[2] = c.cast(get_const, c.c_void_p).value
point_vtable[3] = c.cast(get_mut, c.c_void_p).value
vtable = c.addressof(point_vtable)
grad = getattr(dg, "_ZNK8DistGeom21DistViolationContribs7getGradEPdS1_")
grad.argtypes = [c.c_void_p, c.POINTER(c.c_double), c.POINTER(c.c_double)]
grad.restype = None
EVENTS = []
DIM = 0


@c.CFUNCTYPE(c.c_double, c.c_void_p, c.POINTER(c.c_double))
def log_energy(obj, pos):
    value = energy(obj, pos)
    EVENTS.append({"kind": "energy", "coords": list(pos[:DIM]), "value": value})
    return value


@c.CFUNCTYPE(None, c.c_void_p, c.POINTER(c.c_double), c.POINTER(c.c_double))
def log_grad(obj, pos, out):
    grad(obj, pos, out)
    EVENTS.append(
        {"kind": "gradient", "coords": list(pos[:DIM]), "value": list(out[:DIM])}
    )


class Vec(c.Structure):
    _fields_ = [("begin", c.c_void_p), ("end", c.c_void_p), ("cap", c.c_void_p)]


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


class Param(c.Structure):
    _fields_ = [
        ("i", c.c_uint),
        ("j", c.c_uint),
        ("ub", c.c_double),
        ("lb", c.c_double),
        ("ub2", c.c_double),
        ("lb2", c.c_double),
        ("weight", c.c_double),
    ]


class Obj(c.Structure):
    _fields_ = [
        ("vptr", c.c_void_p),
        ("owner", c.c_void_p),
        ("begin", c.c_void_p),
        ("end", c.c_void_p),
        ("cap", c.c_void_p),
    ]


def vec(arr):
    p = c.addressof(arr)
    return Vec(p, p + c.sizeof(arr), p + c.sizeof(arr))


def solve(row, its):
    global DIM
    n = row["n"]
    DIM = 3 * n
    coords = list(map(float, row["coords"]))
    b = list(map(float, row["bounds"]))
    if n < 1 or len(coords) != 3 * n or len(b) != n * n:
        raise ValueError("invalid input dimensions")
    points = (Point * n)(*(Point(vtable, *coords[3 * i : 3 * i + 3]) for i in range(n)))
    ptrs = (c.c_void_p * n)(*(c.addressof(points[i]) for i in range(n)))
    field = FF()
    field.dim = 3
    field.positions = vec(ptrs)
    obj = Obj()
    ctor(c.byref(obj), c.byref(field))
    entries = []
    for i in range(1, n):
        for j in range(i):
            lo, hi = b[i * n + j], b[j * n + i]
            if hi - lo <= 5.0:
                entries.append(Param(i, j, hi, lo, hi * hi, lo * lo, 1.0))
    if len(entries) != row["constraints"]:
        raise ValueError("constraint count mismatch")
    arr = (Param * len(entries))(*entries)
    v = vec(arr)
    obj.begin = v.begin
    obj.end = v.end
    obj.cap = v.cap
    vptr = c.cast(obj.vptr, c.POINTER(c.c_void_p))
    hook = (c.c_void_p * 5)(*(vptr[i] for i in range(5)))
    hook[2] = c.cast(log_energy, c.c_void_p).value
    hook[3] = c.cast(log_grad, c.c_void_p).value
    obj.vptr = c.addressof(hook)
    contributions = (Shared * 1)(Shared(c.addressof(obj), None))
    field.contribs = vec(contributions)
    initial = (c.c_double * len(coords))(*coords)
    en = energy(c.byref(obj), initial)
    if en != float(row["energy"]):
        raise ValueError(f"initial energy mismatch: {en} != {row['energy']}")
    init(c.byref(field))
    if not field.initialized or field.count != n:
        raise ValueError("force field initialization failed")
    st = minimize(c.byref(field), its, 0.001, 1e-6)
    return {"status": st, "coords": [v for p in points for v in (p.x, p.y, p.z)]}


rows = [json.loads(line) for line in open(sys.argv[1])]
result = []
result = solve(rows[int(sys.argv[3])], 2)
json.dump({"result": result, "events": EVENTS}, open(sys.argv[2], "w"))
print("events", len(EVENTS))
