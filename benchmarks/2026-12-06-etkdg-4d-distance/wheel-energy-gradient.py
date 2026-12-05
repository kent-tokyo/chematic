"""Research probe for the pinned macOS arm64 RDKit 2026.9.3 wheel only.

This uses private C++ ABI layout and raw pointers. Run only in an isolated
process after verifying the wheel hash and platform; it is not a public API.
Arguments: rdkit_dg_gen JSONL, output JSONL. Requires RDKit and NumPy.
"""
import platform
import hashlib
from pathlib import Path
import rdkit
if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
 raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
import ctypes as c
from rdkit import Chem
from rdkit.Chem import rdDistGeom
p=str(Path(rdkit.__file__).parent / '.dylibs/libRDKitDistGeometry.1.dylib')
if hashlib.sha256(Path(p).read_bytes()).hexdigest() != 'ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c':
 raise SystemExit('RDKit library hash does not match the pinned wheel')
lib=c.CDLL(p)
ctor=getattr(lib,'_ZN8DistGeom21DistViolationContribsC1EPN11ForceFields10ForceFieldE');ctor.argtypes=[c.c_void_p,c.c_void_p];ctor.restype=None
energy=getattr(lib,'_ZNK8DistGeom21DistViolationContribs9getEnergyEPd');energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
grad=getattr(lib,'_ZNK8DistGeom21DistViolationContribs7getGradEPdS1_');grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None
class Param(c.Structure):_fields_=[('i',c.c_uint),('j',c.c_uint),('ub',c.c_double),('lb',c.c_double),('ub2',c.c_double),('lb2',c.c_double),('weight',c.c_double)]
class Obj(c.Structure):_fields_=[('vptr',c.c_void_p),('owner',c.c_void_p),('begin',c.c_void_p),('end',c.c_void_p),('cap',c.c_void_p)]
assert c.sizeof(Param)==48 and c.sizeof(Obj)==40
owner=(c.c_uint64*128)(); c.cast(owner,c.POINTER(c.c_uint))[0]=3
obj=Obj();ctor(c.byref(obj),c.byref(owner)); assert obj.owner==c.addressof(owner) and not obj.begin
v=(Param*1)(Param(1,0,1.,0.,1.,0.,1.));obj.begin=c.addressof(v);obj.end=obj.begin+c.sizeof(v);obj.cap=obj.end
pos=(c.c_double*6)(0.,0.,0.,2.,0.,0.);g=(c.c_double*6)();print(energy(c.byref(obj),pos));grad(c.byref(obj),pos,g);print(list(g))
assert energy(c.byref(obj),pos)==9 and list(g)==[-24.,0.,0.,24.,0.,0.]

import json,sys

def eval_distance(bounds,n,coords,dim=3):
 params=[]
 for i in range(1,n):
  for j in range(i):
   lo,hi=bounds[i*n+j],bounds[j*n+i]
   if hi-lo <= 5.0:params.append(Param(i,j,hi,lo,hi*hi,lo*lo,1.))
 owner=(c.c_uint64*128)(); c.cast(owner,c.POINTER(c.c_uint))[0]=dim
 obj=Obj();ctor(c.byref(obj),c.byref(owner)); arr=(Param*len(params))(*params)
 obj.begin=c.addressof(arr);obj.end=obj.begin+c.sizeof(arr);obj.cap=obj.end
 x=(c.c_double*len(coords))(*coords); g=(c.c_double*len(coords))()
 e=energy(c.byref(obj),x);grad(c.byref(obj),x,g)
 return e,list(g),len(params)


rows = []
for index, line in enumerate(open(sys.argv[1])):
 row = json.loads(line)
 n = row['n']
 bounds = list(map(float, row['bounds']))
 coords = list(map(float, row['coords']))
 e, g, k = eval_distance(bounds, n, coords, dim=4)
 rows.append({'index': index, 'energy': e, 'gradient': g, 'constraints': k})
json.dump(rows, open(sys.argv[2], 'w'), separators=(',', ':'))
print('cases', len(rows))
