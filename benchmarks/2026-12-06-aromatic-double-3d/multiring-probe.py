import itertools,json,random,sys
engine=sys.argv[1]
if engine=='rdkit':
 from rdkit import Chem,RDLogger
 from rdkit.Chem import inchi
 RDLogger.DisableLog('rdApp.*')
 def evaluate(s):
  m=Chem.MolFromSmiles(s)
  return inchi.MolToInchi(m) if m else None
else:
 import chematic
 def evaluate(s):return chematic.from_smiles(s).standard_inchi
rng=random.Random(1939);rows=[]
firsts=['c','c(C)','c(=O)','c([H])','c([2H])','[cH]','[13c]','[c-]','[c+]']
for n in range(3,11):
 options=list(itertools.product(('', '=', '-'),repeat=n))
 picks=options if len(options)<=300 else rng.sample(options,300)
 for first in firsts:
  for edges in picks:
   s=first+'1'+''.join(e+'c' for e in edges[:-1])+edges[-1]+'1'
   try:v=evaluate(s)
   except Exception:v=None
   rows.append([s,v])
print(engine,len(rows),sum(bool(r[1]) for r in rows),flush=True)
with open('/private/tmp/chematic-aromatic-multiring-'+engine+'.json','w') as f:json.dump(rows,f,separators=(',',':'))
