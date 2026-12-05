import hashlib,json,random,sys,time
from pathlib import Path
import chematic
name=sys.argv[1]
p=Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi')
lines=[line.split()[0] for line in p.read_text().splitlines() if line.strip()]
a=random.Random(7).sample(lines,500);ex=set(a);b=random.Random(19).sample([x for x in lines if x not in ex],500)
rows=[]
for index,s in enumerate(a+b):
 try:
  m=chematic.from_smiles(s).add_hydrogens()
  atoms=m.atom_table;bonds=m.bond_table;coords=m.rdkit_embed(random_seed=42)
  row={'index':index,'s':s,'atoms':atoms,'bonds':bonds,'coordinates':coords,'error':None}
 except Exception as e:row={'index':index,'s':s,'error':type(e).__name__+': '+str(e)}
 rows.append(row)
 if index%100==99:print(name,index+1,'/',len(a+b),flush=True)
result={'source':name,'corpus_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':rows}
with open('/private/tmp/chematic-aromatic-3d-'+name+'.json','w') as f:json.dump(result,f,separators=(',',':'),allow_nan=False)
