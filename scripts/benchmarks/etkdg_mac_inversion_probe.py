"""Private ABI experiment: run only in a disposable macOS arm64 process."""

import ctypes as c, hashlib, json, math, platform, sys
from pathlib import Path
import rdkit
from rdkit import rdBase, Chem
if platform.system() != "Darwin" or platform.machine() != "arm64" or rdBase.rdkitVersion != "2026.09.3":
 raise SystemExit("requires macOS arm64 and RDKit 2026.09.3")
lib_path=Path(rdkit.__file__).resolve().parent/'.dylibs/libRDKitForceField.1.dylib'
if hashlib.sha256(lib_path.read_bytes()).hexdigest() != '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398':
 raise SystemExit("RDKit library hash mismatch")
if not __debug__:
 raise SystemExit("do not disable validation assertions")
lib=c.CDLL(str(lib_path))
ctor=getattr(lib,'_ZN11ForceFields3UFF16InversionContribC1EPNS_10ForceFieldEjjjjibd')
ctor.argtypes=[c.c_void_p,c.c_void_p,c.c_uint,c.c_uint,c.c_uint,c.c_uint,c.c_int,c.c_bool,c.c_double]
ctor.restype=None
energy=getattr(lib,'_ZNK11ForceFields3UFF16InversionContrib9getEnergyEPd'); energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
grad=getattr(lib,'_ZNK11ForceFields3UFF16InversionContrib7getGradEPdS2_');grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None

def calc(coords, indices, carbonyl, z=6, scale=1.0):
 n=len(coords)//3
 assert len(coords)%3==0 and len(set(indices))==4 and all(0<=i<n for i in indices)
 owner=(c.c_uint64*128)(); pointers=(c.c_void_p*n)(); addr=c.addressof(pointers); owner[4]=addr; owner[5]=addr+c.sizeof(pointers); owner[6]=owner[5]
 obj=(c.c_uint64*32)();ctor(c.byref(obj),c.byref(owner),*indices,z,carbonyl,scale)
 assert obj[1]==c.addressof(owner)
 p=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))();e=energy(c.byref(obj),p);grad(c.byref(obj),p,g)
 return e,list(g)
# Non-degenerate preflight: independently check all coordinate derivatives.
p=[1.1,0.1,0.2,0.,0.,0.,0.2,1.2,0.1,0.3,0.2,1.1]
e,g=calc(p,[0,1,2,3],False)
for i in range(12):
 h=1e-6;a=p.copy();b=p.copy();a[i]+=h;b[i]-=h
 fd=(calc(a,[0,1,2,3],False)[0]-calc(b,[0,1,2,3],False)[0])/(2*h)
 assert abs(fd-g[i])<1e-7,(i,fd,g[i])
rows=json.load(open(sys.argv[1]))['cases']; out=[]
for row in rows:
 mol=Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
 assert 3*mol.GetNumAtoms()==len(row['coords'])
 for atom in mol.GetAtoms():
  z=atom.GetAtomicNum()
  if z not in [6,7,8] or atom.GetHybridization()!=Chem.HybridizationType.SP2 or atom.GetDegree()!=3: continue
  neighbours=list(atom.GetNeighbors()); carbonyl=z==6 and any(n.GetAtomicNum()==8 and n.GetHybridization()==Chem.HybridizationType.SP2 for n in neighbours)
  a,b,d=[n.GetIdx() for n in neighbours]; center=atom.GetIdx()
  for ids in [[a,center,b,d],[a,center,d,b],[b,center,d,a]]:
   e,g=calc(row['coords'],ids,carbonyl,z,10.0)
   assert math.isfinite(e) and all(map(math.isfinite,g))
   out.append({'index':row['index'],'seed':row['seed'],'smiles':row['smiles'],'coords':row['coords'],'indices':ids,'z':z,'carbonyl':carbonyl,'scale':10.0,'energy':e,'gradient':g})
json.dump(out,open(sys.argv[2],'w'),allow_nan=False)
print('preflight passed; cases',len(out))
