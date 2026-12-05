import json,sys
from pathlib import Path
import standalone_minimizer as fma
inp=json.loads(Path(sys.argv[1]).read_text())['cases'];ref=json.loads(Path(sys.argv[2]).read_text());lookup={(x['index'],x['seed'],x['iterations']):x for x in ref}; rows=[]
for i in inp:
 for n in (1,2,4,8,9,10,11,12,13,14,15,16,32):
  r=lookup[i['index'],i['seed'],n];row={'index':i['index'],'seed':i['seed'],'iterations':n}
  for name,mod in [('fma',fma)]:
   status,coords=mod.minimize(i['coords'],i['terms'],n)
   row[name]={'status_equal':status==r['status'],'exact':coords==r['coords'],'max_delta':max(abs(a-b) for a,b in zip(coords,r['coords'])),'status':status}
  rows.append(row)
Path(sys.argv[3]).write_text(json.dumps(rows,separators=(',',':'))+'\n')
for n in (1,2,4,8,16,32):
 z=[r for r in rows if r['iterations']==n]
 print(n,'cases',len(z),*[f"{name}:exact={sum(r[name]['exact'] for r in z)} status={sum(r[name]['status_equal'] for r in z)} max={max(r[name]['max_delta'] for r in z):.6g}" for name in ['fma']])
