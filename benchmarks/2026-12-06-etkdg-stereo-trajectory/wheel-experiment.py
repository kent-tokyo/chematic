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
        ("w", c.c_double),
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



chiral_ctor = getattr(dg, "_ZN8DistGeom23ChiralViolationContribsC1EPN11ForceFields10ForceFieldE")
chiral_ctor.argtypes = [c.c_void_p,c.c_void_p]
chiral_ctor.restype = None
calc_energy = getattr(fflib,"_ZN11ForceFields10ForceField10calcEnergyEPd")
calc_energy.argtypes = [c.c_void_p,c.POINTER(c.c_double)]; calc_energy.restype = c.c_double
calc_grad = getattr(fflib,"_ZN11ForceFields10ForceField8calcGradEPdS1_")
calc_grad.argtypes = [c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)]; calc_grad.restype = None
class ChiralParam(c.Structure):
    _fields_ = [("i1",c.c_uint),("i2",c.c_uint),("i3",c.c_uint),("i4",c.c_uint),("upper",c.c_double),("lower",c.c_double),("weight",c.c_double)]
assert c.sizeof(ChiralParam)==40
# Source-level reproduction of the inlined FourthDimContribs. This is not a
# call to a published-wheel symbol; only dist, chiral and minimizer are wheel code.
class Fourth(c.Structure):
    _fields_ = [("vptr",c.c_void_p),("owner",c.c_void_p),("n",c.c_uint)]
@c.CFUNCTYPE(c.c_double,c.c_void_p,c.POINTER(c.c_double))
def fourth_energy(ptr,pos):
    n=c.cast(ptr,c.POINTER(Fourth)).contents.n
    value=0.0
    for i in range(n): value += 0.1 * pos[4*i+3] * pos[4*i+3]
    return value
@c.CFUNCTYPE(None,c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double))
def fourth_grad(ptr,pos,grad):
    n=c.cast(ptr,c.POINTER(Fourth)).contents.n
    for i in range(n): grad[4*i+3] += 0.1 * pos[4*i+3]
fourth_vtable=(c.c_void_p*5)()
fourth_vtable[2]=c.cast(fourth_energy,c.c_void_p).value
fourth_vtable[3]=c.cast(fourth_grad,c.c_void_p).value

def solve(row,its):
    n=row["n"];coords=row["initial"];b=row["bounds"]
    if n < 1 or len(coords) != 4*n or len(b) != n*n:
        raise ValueError("invalid input dimensions")
    for term in row["chiral"]:
        if len(term["idx"]) != 5 or any(i < 0 or i >= n for i in term["idx"]):
            raise ValueError("invalid chiral indices")
        if term["lower"] > term["upper"]:
            raise ValueError("invalid chiral bounds")
    points=(Point*n)(*(Point(vtable,*coords[4*i:4*i+4]) for i in range(n)))
    ptrs=(c.c_void_p*n)(*(c.addressof(points[i]) for i in range(n)))
    field=FF();field.dim=4;field.positions=vec(ptrs)
    dist=Obj();ctor(c.byref(dist),c.byref(field)); entries=[]
    for i in range(1,n):
        for j in range(i):
            lo,hi=b[i*n+j],b[j*n+i]
            if hi-lo<=5.0:entries.append(Param(i,j,hi,lo,hi*hi,lo*lo,1.0))
    darr=(Param*len(entries))(*entries);dv=vec(darr);dist.begin=dv.begin;dist.end=dv.end;dist.cap=dv.cap
    chiral=Obj();chiral_ctor(c.byref(chiral),c.byref(field))
    ce=[]
    for term in row["chiral"]:
        ce.append(ChiralParam(*term["idx"][1:],term["upper"],term["lower"],1.0))
    carr=(ChiralParam*len(ce))(*ce);cv=vec(carr);chiral.begin=cv.begin;chiral.end=cv.end;chiral.cap=cv.cap
    fourth=Fourth(c.addressof(fourth_vtable),c.addressof(field),n)
    contributions=(Shared*3)(Shared(c.addressof(dist),None),Shared(c.addressof(chiral),None),Shared(c.addressof(fourth),None))
    field.contribs=vec(contributions)
    p=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))()
    init(c.byref(field));e=calc_energy(c.byref(field),p);calc_grad(c.byref(field),p,g)
    st=minimize(c.byref(field),its,0.001,1e-6)
    return {"index":row["index"],"iterations":its,"energy":e,"gradient":list(g),"status":st,"coords":[v for pt in points for v in (pt.x,pt.y,pt.z,pt.w)]}

# Check the fabricated fourth-dimension callbacks before passing them to C++.
probe=Fourth(c.addressof(fourth_vtable),None,2)
probe_pos=(c.c_double*8)(0,0,0,2,0,0,0,-3)
probe_grad=(c.c_double*8)()
assert abs(fourth_energy(c.byref(probe),probe_pos)-1.3)<1e-15
fourth_grad(c.byref(probe),probe_pos,probe_grad)
assert abs(probe_grad[3]-0.2)<1e-15 and abs(probe_grad[7]+0.3)<1e-15
assert all(probe_grad[i]==0 for i in (0,1,2,4,5,6))
rows=json.load(open(sys.argv[1]));out=[]
for row in rows:
    for its in (1,2,10,100,400): out.append(solve(row,its))
json.dump(out,open(sys.argv[2],"w"),separators=(",",":"));print("rows",len(out))
