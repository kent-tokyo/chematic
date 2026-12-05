"""Probe native AngleConstraintContribs in a pinned macOS arm64 wheel."""
import ctypes as c
import hashlib
import json
import math
import platform
import random
import sys
from pathlib import Path
import rdkit

if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
    raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
lib = Path(rdkit.__file__).parent / '.dylibs/libRDKitForceField.1.dylib'
if hashlib.sha256(lib.read_bytes()).hexdigest() != '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398':
    raise SystemExit('wheel library hash mismatch')
ff = c.CDLL(str(lib))
class Obj(c.Structure):
    _fields_ = [('vptr', c.c_void_p), ('owner', c.c_void_p), ('begin', c.c_void_p), ('end', c.c_void_p), ('cap', c.c_void_p)]
class Term(c.Structure):
    _fields_ = [('i', c.c_uint), ('j', c.c_uint), ('k', c.c_uint), ('lo', c.c_double), ('hi', c.c_double), ('weight', c.c_double)]
assert c.sizeof(Obj) == 40 and c.sizeof(Term) == 40
ctor = getattr(ff, '_ZN11ForceFields23AngleConstraintContribsC1EPNS_10ForceFieldE')
energy = getattr(ff, '_ZNK11ForceFields23AngleConstraintContribs9getEnergyEPd')
grad = getattr(ff, '_ZNK11ForceFields23AngleConstraintContribs7getGradEPdS1_')
ctor.argtypes = [c.c_void_p, c.c_void_p]
energy.argtypes = [c.c_void_p, c.POINTER(c.c_double)]
energy.restype = c.c_double
grad.argtypes = [c.c_void_p, c.POINTER(c.c_double), c.POINTER(c.c_double)]

def calc(dim, coords, terms):
    owner = (c.c_uint64 * 128)()
    c.cast(owner, c.POINTER(c.c_uint))[0] = dim
    obj = Obj()
    ctor(c.byref(obj), c.byref(owner))
    if obj.owner != c.addressof(owner) or obj.begin:
        raise SystemExit('unexpected wheel ABI')
    arr = (Term * len(terms))(*(Term(*t) for t in terms))
    obj.begin = c.addressof(arr)
    obj.end = obj.begin + c.sizeof(arr)
    obj.cap = obj.end
    pos = (c.c_double * len(coords))(*coords)
    g = (c.c_double * len(coords))()
    e = energy(c.byref(obj), pos)
    grad(c.byref(obj), pos, g)
    return e, list(g)

rng = random.Random(20261206)
cases = []
for dim in (3, 4):
    xyzs = [[1., 0., 0., 0., 0., 0., -1., 0., 0.],
            [1., 0., 0., 0., 0., 0., -math.cos(math.radians(0.5)), math.sin(math.radians(0.5)), 0.],
            [0., 0., 0., 0., 0., 0., -1., 0., 0.]]
    xyzs += [[rng.uniform(-2, 2) for _ in range(9)] for _ in range(15)]
    for xyz in xyzs:
        coords = [v for i in range(3) for v in (xyz[3*i:3*i+3] + ([0.3*i] if dim == 4 else []))]
        terms = [[0, 1, 2, 179., 180., 0.1], [2, 1, 0, 179., 180., 0.05]]
        e, g = calc(dim, coords, terms)
        cases.append({'dimension': dim, 'coordinates': coords, 'terms': terms, 'energy': e, 'gradient': g})
Path(sys.argv[1]).write_text(json.dumps(cases, indent=2) + '\n')
print('cases', len(cases))
