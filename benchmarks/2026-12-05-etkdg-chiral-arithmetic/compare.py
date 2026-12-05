import ctypes as c,json,os,sys
from pathlib import Path
lib=c.CDLL(os.environ["ETKDG_CHIRAL_DYLIB"]);f=lib.evaluate;f.argtypes=[c.POINTER(c.c_double),c.c_size_t,c.POINTER(c.c_size_t),c.POINTER(c.c_double),c.c_size_t,c.POINTER(c.c_double)];f.restype=c.c_double
def eval(pos,ts):
 p=(c.c_double*len(pos))(*pos);idx=(c.c_size_t*(4*len(ts)))(*(x for t in ts for x in t['indices']));b=(c.c_double*(3*len(ts)))(*(x for t in ts for x in (t['lower'],t['upper'],t['weight'])));g=(c.c_double*len(pos))();return f(p,len(pos),idx,b,len(ts),g),list(g)
p=[1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,0.];t={'indices':[0,1,2,3],'lower':2.,'upper':100.,'weight':1.};val,g=eval(p,[t]);assert abs(val-1.)<1e-14
for i in range(len(p)):
 a=p.copy();b=p.copy();a[i]+=1e-6;b[i]-=1e-6;fd=(eval(a,[t])[0]-eval(b,[t])[0])/2e-6;assert abs(fd-2*g[i])<1e-7
inp=json.loads(Path(sys.argv[1]).read_text())['cases'];ref=json.loads(Path(sys.argv[2]).read_text())['cases'];assert len(inp)==len(ref);rows=[]
for x,y in zip(inp,ref):
 assert (x['index'],x['case'])==(y['index'],y['case']);v,g=eval(x['coords'],x['terms']);rows.append({'index':x['index'],'case':x['case'],'energy_exact':v==y['energy'],'gradient_exact':g==y['gradient'],'energy_delta':abs(v-y['energy']),'gradient_max_delta':max(abs(a-b) for a,b in zip(g,y['gradient'])),'energy':v})
Path(sys.argv[3]).write_text(json.dumps(rows,indent=2)+'\n');print('cases',len(rows),'energy exact',sum(x['energy_exact'] for x in rows),'gradient exact',sum(x['gradient_exact'] for x in rows),'max energy delta',max(x['energy_delta'] for x in rows),'max grad delta',max(x['gradient_max_delta'] for x in rows),'nonzero',sum(x['energy']>0 for x in rows))
