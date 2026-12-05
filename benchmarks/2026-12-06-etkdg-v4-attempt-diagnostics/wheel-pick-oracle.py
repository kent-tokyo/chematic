"""Probe RDKit's native seeded random-distance matrix on its pinned wheel.

Uses private C++ ABI layout and a ctypes virtual getVal callback. Run only in
an isolated process on the pinned macOS arm64 wheel.
"""
import ctypes as c
import hashlib
import json
import platform
import random
import struct
import sys
from pathlib import Path
import rdkit
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3':
    raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
lib=Path(rdkit.__file__).parent/'.dylibs/libRDKitDistGeometry.1.dylib'
if hashlib.sha256(lib.read_bytes()).hexdigest()!='ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c':
    raise SystemExit('library hash mismatch')
dll=c.CDLL(str(lib))
f=getattr(dll,'_ZN8DistGeom17pickRandomDistMatERKNS_12BoundsMatrixERN9RDNumeric10SymmMatrixIdEEi')
f.argtypes=[c.c_void_p,c.c_void_p,c.c_int];f.restype=c.c_double
class Bounds(c.Structure):
    _fields_=[('vptr',c.c_void_p),('n',c.c_uint),('cols',c.c_uint),('size',c.c_uint),('padding',c.c_uint),('data',c.c_void_p),('count',c.c_void_p)]
class Symm(c.Structure):
    _fields_=[('n',c.c_uint),('size',c.c_uint),('data',c.c_void_p),('count',c.c_void_p)]
if c.sizeof(Bounds)!=40 or c.sizeof(Symm)!=24: raise SystemExit('unsupported ABI layout')
bits=lambda x: struct.unpack('<Q',struct.pack('<d',x))[0]
rng=random.Random(20261206); cases=[]
for case in range(64):
    n=2+case%9; matrix=[[0.0]*n for _ in range(n)]
    for i in range(1,n):
        for j in range(i):
            lo=rng.uniform(0.1,5.0);hi=lo+rng.uniform(0.001,20.0)
            matrix[i][j]=lo;matrix[j][i]=hi
    callback=c.CFUNCTYPE(c.c_double,c.c_void_p,c.c_uint,c.c_uint)(lambda _,i,j:matrix[i][j])
    vtable=(c.c_void_p*8)();vtable[2]=c.cast(callback,c.c_void_p).value
    packed=(c.c_double*(n*(n+1)//2))()
    b=Bounds(c.addressof(vtable),n,n,n*n,0,0,0);m=Symm(n,len(packed),c.addressof(packed),0)
    seed=1+case*37;largest=f(c.byref(b),c.byref(m),seed)
    cases.append({'n':n,'seed':seed,'bounds_bits':[bits(x) for row in matrix for x in row],
                  'packed_bits':[bits(x) for x in packed],'largest_bits':bits(largest)})
Path(sys.argv[1]).write_text(json.dumps(cases,indent=2)+'\n')
print('cases',len(cases))
