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

def calc(coords,weight,dim):
 owner=(c.c_uint64*128)();c.cast(owner,c.POINTER(c.c_uint))[0]=dim
 obj=Obj();ctor(c.byref(obj),c.byref(owner))
 if obj.owner!=c.addressof(owner) or obj.begin: raise SystemExit('unexpected object layout')
 params=(Param*1)(Param(0,1,2,3,weight));obj.begin=c.addressof(params);obj.end=obj.begin+c.sizeof(params);obj.cap=obj.end
 p=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))();e=energy(c.byref(obj),p);grad(c.byref(obj),p,g)
 return e,list(g)
pts=[[[1.,0.,0.],[0.,0.,0.],[0.,1.,0.],[.2,.3,.4]],[[.3,-.1,.6],[1.2,.8,-.2],[-.5,1.1,.3],[.7,-1.3,1.2]],[[1.,0.,0.],[0.,0.,0.],[0.,1.,0.],[-1.,-.5,0.]],[[.7,1.,-.5],[-.3,.2,.1],[1.8,-.6,.3],[-.2,.4,-1.3]]]
rng=random.Random(621)
while len(pts)<44:
 p=[[rng.uniform(-2,2) for _ in range(3)] for _ in range(4)]
 def sub(a,b): return [x-y for x,y in zip(a,b)]
 def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
 a,b,third=(sub(p[i],p[1]) for i in (0,2,3));n=cross(a,b)
 norm=lambda v: math.sqrt(sum(x*x for x in v))
 if min(norm(a),norm(b),norm(third),norm(n))<0.4: continue
 if abs(sum(x*y for x,y in zip(n,third))/(norm(n)*norm(third)))>0.96: continue
 pts.append(p)
out=[]
for d in (3,4):
 for i,p in enumerate(pts):
  coords=[v for j,x in enumerate(p) for v in (x if d==3 else x+[.3*(j-1)])];w=[.01,.02,1.,.001][i%4];e,g=calc(coords,w,d)
  for j in range(len(coords)):
   a=coords.copy();b=coords.copy();a[j]+=1e-6;b[j]-=1e-6;fd=(calc(a,w,d)[0]-calc(b,w,d)[0])/2e-6
   if not math.isfinite(fd) or not math.isfinite(g[j]) or abs(fd-g[j])>=max(1e-6,abs(fd)*1e-7): raise ValueError((i,j,fd,g[j]))
  out.append({'dimension':d,'points':coords,'weight':w,'energy':e,'gradient':g})
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n');print('cases',len(out),'finite-differences passed')
