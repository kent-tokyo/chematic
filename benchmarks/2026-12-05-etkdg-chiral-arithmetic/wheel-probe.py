"""Hash-pinned macOS wheel chiral field private ABI; disposable child process only."""
import ctypes as c,hashlib,json,math,platform,sys
from pathlib import Path
import rdkit
from rdkit.Chem import rdBase
p=Path(rdkit.__file__).resolve().parent/'.dylibs/libRDKitDistGeometry.1.dylib'
assert platform.system()=='Darwin' and platform.machine()=='arm64' and rdBase.rdkitVersion=='2026.09.3'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c'
lib=c.CDLL(str(p));ctor=getattr(lib,'_ZN8DistGeom23ChiralViolationContribsC1EPN11ForceFields10ForceFieldE');ctor.argtypes=[c.c_void_p,c.c_void_p];ctor.restype=None
energy=getattr(lib,'_ZNK8DistGeom23ChiralViolationContribs9getEnergyEPd');energy.argtypes=[c.c_void_p,c.POINTER(c.c_double)];energy.restype=c.c_double
grad=getattr(lib,'_ZNK8DistGeom23ChiralViolationContribs7getGradEPdS1_');grad.argtypes=[c.c_void_p,c.POINTER(c.c_double),c.POINTER(c.c_double)];grad.restype=None
class Param(c.Structure):_fields_=[('i1',c.c_uint),('i2',c.c_uint),('i3',c.c_uint),('i4',c.c_uint),('upper',c.c_double),('lower',c.c_double),('weight',c.c_double)]
class Obj(c.Structure):_fields_=[('vptr',c.c_void_p),('owner',c.c_void_p),('begin',c.c_void_p),('end',c.c_void_p),('cap',c.c_void_p)]
assert c.sizeof(Param)==40 and c.sizeof(Obj)==40
def evaluate(coords,terms,dim=4):
 assert len(coords)%dim==0 and all(len(t['indices'])==4 and len(set(t['indices']))==4 and all(0<=x<len(coords)//dim for x in t['indices']) and t['lower']<=t['upper'] for t in terms)
 owner=(c.c_uint64*128)();c.cast(owner,c.POINTER(c.c_uint))[0]=dim;obj=Obj();ctor(c.byref(obj),c.byref(owner));assert obj.owner==c.addressof(owner) and not obj.begin
 entries=(Param*len(terms))(*(Param(*t['indices'],t['upper'],t['lower'],t['weight']) for t in terms));obj.begin=c.addressof(entries);obj.end=obj.begin+c.sizeof(entries);obj.cap=obj.end
 arr=(c.c_double*len(coords))(*coords);g=(c.c_double*len(coords))();val=energy(c.byref(obj),arr);grad(c.byref(obj),arr,g);return val,list(g)
p0=[1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,0.];term={'indices':[0,1,2,3],'lower':2.,'upper':100.,'weight':1.};value,g=evaluate(p0,[term]);assert abs(value-1.)<1e-14
for i in range(len(p0)):
 a=p0.copy();b=p0.copy();a[i]+=1e-6;b[i]-=1e-6;d=(evaluate(a,[term])[0]-evaluate(b,[term])[0])/2e-6
 assert abs(d-2*g[i])<1e-7,(i,d,g[i])
rows=json.loads(Path(sys.argv[1]).read_text())['cases'];out=[]
for row in rows:
 e,g=evaluate(row['coords'],row['terms']);out.append({'index':row['index'],'case':row['case'],'energy':e,'gradient':g})
Path(sys.argv[2]).write_text(json.dumps({'library_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'cases':out},separators=(',',':'))+'\n');print('preflight passed; cases',len(out))
