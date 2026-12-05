import ctypes as c, hashlib, json, math, platform, random, sys
from pathlib import Path
import rdkit
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3':
 raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
p=Path(rdkit.__file__).parent/'.dylibs/libRDKitForceFieldHelpers.1.dylib'
if hashlib.sha256(p.read_bytes()).hexdigest()!='a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53':
 raise SystemExit('RDKit ForceFieldHelpers library hash mismatch')
lib=c.CDLL(str(p));ctor=getattr(lib,'_ZN11ForceFields9CrystalFF17PlanarityContribsC1EPNS_10ForceFieldE');ctor.argtypes=[c.c_void_p,c.c_void_p];ctor.restype=None
energy=getattr(lib,'_ZNK11ForceFields9CrystalFF17PlanarityContribs9getEnergyEPd');energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
grad=getattr(lib,'_ZNK11ForceFields9CrystalFF17PlanarityContribs7getGradEPdS2_');grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None
class Param(c.Structure):_fields_=[('i1',c.c_size_t),('i2',c.c_size_t),('i3',c.c_size_t),('i4',c.c_size_t),('weight',c.c_double)]
class Obj(c.Structure):_fields_=[('vptr',c.c_void_p),('owner',c.c_void_p),('begin',c.c_void_p),('end',c.c_void_p),('cap',c.c_void_p)]
if c.sizeof(Param)!=40 or c.sizeof(Obj)!=40:
 raise SystemExit('unsupported C++ ABI layout')


def calc(coords, weight, dim, terms):
 owner=(c.c_uint64*128)();c.cast(owner,c.POINTER(c.c_uint))[0]=dim
 obj=Obj();ctor(c.byref(obj),c.byref(owner))
 if obj.owner!=c.addressof(owner) or obj.begin: raise SystemExit('unexpected object layout')
 params=(Param*len(terms))(*(Param(*t,weight) for t in terms))
 obj.begin=c.addressof(params);obj.end=obj.begin+c.sizeof(params);obj.cap=obj.end
 p=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))();e=energy(c.byref(obj),p);grad(c.byref(obj),p,g)
 return e,list(g)

source=Path(__file__).resolve().parents[2]/'crates/chematic-3d/src/rdkit_embed/planarity/rdkit_wheel_fixture.json'
rows=json.loads(source.read_text());out=[]
impropers=[[0,1,2,3],[1,0,3,2]]
terms=[]
for a,center,b,d in impropers:
 terms.extend([[a,center,b,d],[a,center,d,b],[b,center,d,a]])
for row in [*rows[:4],*rows[44:48]]:
 coords=row['points'];dim=row['dimension'];weight=0.002
 e,g=calc(coords,weight,dim,terms)
 for j in range(len(coords)):
  a=coords.copy();b=coords.copy();a[j]+=1e-6;b[j]-=1e-6
  fd=(calc(a,weight,dim,terms)[0]-calc(b,weight,dim,terms)[0])/2e-6
  if not math.isfinite(fd) or not math.isfinite(g[j]) or abs(fd-g[j])>=max(1e-6,abs(fd)*1e-7): raise ValueError((dim,j,fd,g[j]))
 out.append({'dimension':dim,'points':coords,'force_constant':weight,'impropers':impropers,'energy':e,'gradient':g})
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
print('cases',len(out),'terms',len(terms),'finite-differences passed')
