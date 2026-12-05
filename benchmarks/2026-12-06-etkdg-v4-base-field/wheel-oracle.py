"""Private ABI probe: pinned macOS RDKit wheel, isolated process only."""
import ctypes as c, hashlib, json, platform, random, sys
from pathlib import Path
import rdkit
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3': raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
root=Path(rdkit.__file__).parent/'.dylibs'
for name,digest in [('libRDKitForceField.1.dylib','9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398'),('libRDKitDistGeometry.1.dylib','ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c')]:
 if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest: raise SystemExit('library hash mismatch: '+name)
ff=c.CDLL(str(root/'libRDKitForceField.1.dylib'));dg=c.CDLL(str(root/'libRDKitDistGeometry.1.dylib'))
class Obj(c.Structure):_fields_=[('vptr',c.c_void_p),('owner',c.c_void_p),('begin',c.c_void_p),('end',c.c_void_p),('cap',c.c_void_p)]
class Dist(c.Structure):_fields_=[('i',c.c_uint),('j',c.c_uint),('ub',c.c_double),('lb',c.c_double),('ub2',c.c_double),('lb2',c.c_double),('weight',c.c_double)]
class Harm(c.Structure):_fields_=[('i',c.c_uint),('j',c.c_uint),('lb',c.c_double),('ub',c.c_double),('weight',c.c_double)]
class Chiral(c.Structure):_fields_=[('i1',c.c_uint),('i2',c.c_uint),('i3',c.c_uint),('i4',c.c_uint),('ub',c.c_double),('lb',c.c_double),('weight',c.c_double)]
if (c.sizeof(Obj),c.sizeof(Dist),c.sizeof(Harm),c.sizeof(Chiral))!=(40,48,32,40):raise SystemExit('unsupported ABI layout')
def funcs(lib,ctor_name,energy_name,grad_name):
 ctor=getattr(lib,ctor_name);ctor.argtypes=[c.c_void_p,c.c_void_p];ctor.restype=None
 energy=getattr(lib,energy_name);energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
 grad=getattr(lib,grad_name);grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None
 return ctor,energy,grad
D=funcs(dg,'_ZN8DistGeom21DistViolationContribsC1EPN11ForceFields10ForceFieldE','_ZNK8DistGeom21DistViolationContribs9getEnergyEPd','_ZNK8DistGeom21DistViolationContribs7getGradEPdS1_')
C=funcs(dg,'_ZN8DistGeom23ChiralViolationContribsC1EPN11ForceFields10ForceFieldE','_ZNK8DistGeom23ChiralViolationContribs9getEnergyEPd','_ZNK8DistGeom23ChiralViolationContribs7getGradEPdS1_')
H=funcs(ff,'_ZN11ForceFields26DistanceConstraintContribsC1EPNS_10ForceFieldE','_ZNK11ForceFields26DistanceConstraintContribs9getEnergyEPd','_ZNK11ForceFields26DistanceConstraintContribs7getGradEPdS1_')
def eval_component(owner,funcs,kind,terms,pos,gradient):
 ctor,energy,grad=funcs;obj=Obj();ctor(c.byref(obj),c.byref(owner))
 if obj.owner!=c.addressof(owner) or obj.begin:raise SystemExit('unexpected object layout')
 array=(kind*len(terms))(*(kind(*t) for t in terms));obj.begin=c.addressof(array);obj.end=obj.begin+c.sizeof(array);obj.cap=obj.end
 e=energy(c.byref(obj),pos);grad(c.byref(obj),pos,gradient);return e

def evaluate(dim, coords, bounds, bonds, csets, scale):
 n=len(coords)//dim;adj=[set() for _ in range(n)]
 for a,b in bonds:adj[a].add(b);adj[b].add(a)
 short=set()
 for a in range(n):
  for b in adj[a]:
   short.add(tuple(sorted((a,b))))
   for z in adj[b]:
    if z!=a:short.add(tuple(sorted((a,z))))
 d=[];h=[]
 for i in range(1,n):
  for j in range(i):
   lo,hi=bounds[i*n+j],bounds[j*n+i]
   if (j,i) in short:h.append((i,j,lo,hi,10.0))
   else:d.append((i,j,hi,lo,hi*hi,lo*lo,2.15*scale))
 ch=[(*v['idx'][1:],v['upper'],v['lower'],1.0) for v in csets] if dim==4 else []
 owner=(c.c_uint64*128)();c.cast(owner,c.POINTER(c.c_uint))[0]=dim
 pos=(c.c_double*len(coords))(*coords);gradient=(c.c_double*len(coords))()
 # The wheel code handles these three terms. The fourth term is a direct
 # source-formula callback, because RDKit compiles its implementation inline.
 ce=eval_component(owner,C,Chiral,ch,pos,gradient)
 fe=0.0
 if dim==4:
  for i in range(n):fe+=2.15*coords[4*i+3]*coords[4*i+3];gradient[4*i+3]+=2.15*coords[4*i+3]
 de=eval_component(owner,D,Dist,d,pos,gradient)
 he=eval_component(owner,H,Harm,h,pos,gradient)
 return ce+fe+de+he,list(gradient)

cases=[]
bounds=[0.,1.5,1.6,1.7, .6,0.,1.7,1.8, .7,.8,0.,1.9, .8,.9,1.0,0.]
positions=[[.1,.2,.3,1.7,-.2,.4,.6,1.9,-.4,-.8,.3,1.6],[0.,0.,0.,1.,0.,0.,0.,1.,0.,0.,0.,1.]]
graphs=[[[0,1],[1,2],[2,3]],[[0,1],[1,2],[2,0]]]
chiral=[{'idx':[0,0,1,2,3],'lower':-.2,'upper':.2}]
for dim in (3,4):
 for xyz in positions:
  coords=[v for i in range(4) for v in (xyz[3*i:3*i+3] if dim==3 else xyz[3*i:3*i+3]+[.25*(i-1)])]
  for bonds in graphs:
   e,g=evaluate(dim,coords,bounds,bonds,chiral,.75)
   cases.append({'dim':dim,'coords':coords,'bounds':bounds,'bonds':bonds,'chiral':chiral,'distance_scale':.75,'energy':e,'gradient':g})
rng=random.Random(4881)
for dim in (3,4):
 for i in range(16):
  coords=[rng.uniform(-1.5,1.5) for _ in range(4*dim)]
  bonds=[graphs[0],graphs[1],[[0,1]],[]][i%4]
  scale=[0.0,0.5,0.75,1.0][i%4]
  e,g=evaluate(dim,coords,bounds,bonds,chiral,scale)
  cases.append({'dim':dim,'coords':coords,'bounds':bounds,'bonds':bonds,'chiral':chiral,'distance_scale':scale,'energy':e,'gradient':g})
Path(sys.argv[1]).write_text(json.dumps(cases,indent=2)+'\n')
print('cases',len(cases))
