import ctypes as c,hashlib,json,math,platform,random,sys
from pathlib import Path
import rdkit
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3': raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
p=Path(rdkit.__file__).parent/'.dylibs/libRDKitForceField.1.dylib'
if hashlib.sha256(p.read_bytes()).hexdigest()!='9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398': raise SystemExit('library hash mismatch')
lib=c.CDLL(str(p));ctor=getattr(lib,'_ZN11ForceFields26DistanceConstraintContribsC1EPNS_10ForceFieldE');ctor.argtypes=[c.c_void_p,c.c_void_p];ctor.restype=None
energy=getattr(lib,'_ZNK11ForceFields26DistanceConstraintContribs9getEnergyEPd');energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
grad=getattr(lib,'_ZNK11ForceFields26DistanceConstraintContribs7getGradEPdS1_');grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None
class Param(c.Structure): _fields_=[('i',c.c_uint),('j',c.c_uint),('lower',c.c_double),('upper',c.c_double),('weight',c.c_double)]
class Obj(c.Structure): _fields_=[('vptr',c.c_void_p),('owner',c.c_void_p),('begin',c.c_void_p),('end',c.c_void_p),('cap',c.c_void_p)]
if c.sizeof(Param)!=32 or c.sizeof(Obj)!=40: raise SystemExit('unsupported ABI layout')
def calc(coords,dim,terms):
 owner=(c.c_uint64*128)();c.cast(owner,c.POINTER(c.c_uint))[0]=dim
 obj=Obj();ctor(c.byref(obj),c.byref(owner))
 if obj.owner!=c.addressof(owner) or obj.begin: raise SystemExit('unexpected object layout')
 v=(Param*len(terms))(*(Param(*t) for t in terms));obj.begin=c.addressof(v);obj.end=obj.begin+c.sizeof(v);obj.cap=obj.end
 pos=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))();e=energy(c.byref(obj),pos);grad(c.byref(obj),pos,g)
 return e,list(g)
cases=[{'dim':4,'coords':[0.,0.,0.,0.,0.,0.,0.,2.],'terms':[[0,1,0.,1.,10.]]}, {'dim':4,'coords':[1.1,.2,-.1,.3,-.3,.8,.5,1.2,.2,1.5,-.7,.4], 'terms':[[0,1,.8,1.2,10.],[0,2,1.,2.,3.],[1,2,1.8,2.2,5.]]}, {'dim':3,'coords':[1.1,.2,-.1,-.3,.8,.5,.2,1.5,-.7], 'terms':[[0,1,.8,1.2,10.],[0,2,1.,2.,3.],[1,2,1.8,2.2,5.]]}]
rng=random.Random(529)
for dim in (3,4):
 for _ in range(32):
  coords=[rng.uniform(-2.0,2.0) for _ in range(4*dim)]
  terms=[[0,1,.7,1.4,10.],[1,2,1.1,2.1,5.],[2,3,.5,2.5,3.]]
  cases.append({'dim':dim,'coords':coords,'terms':terms})
for row in cases:
 e,g=calc(row['coords'],row['dim'],row['terms']);row['energy']=e;row['gradient']=g
 h=1e-6;finite=[]
 for i in range(len(g)):
  a=row['coords'].copy();b=a.copy();a[i]+=h;b[i]-=h;finite.append((calc(a,row['dim'],row['terms'])[0]-calc(b,row['dim'],row['terms'])[0])/(2*h))
 row['finite_difference']=finite
Path(sys.argv[1]).write_text(json.dumps(cases,indent=2)+'\n')
print('pure-4D violation energy:',cases[0]['energy'],'wheel fourth gradients:',cases[0]['gradient'][3::4],'finite differences:',cases[0]['finite_difference'][3::4])
