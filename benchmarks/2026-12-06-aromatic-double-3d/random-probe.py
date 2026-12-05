import random,json,sys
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
rng=random.Random(1939001);rows=[]; symbols=['c']*5+['c(C)','c(=O)','c([H])','c([2H])','[cH]','[13c]','[c-]','[c+]','n','o']
for _ in range(15000):
 n=rng.randrange(3,11);atoms=[rng.choice(symbols) for i in range(n)]; edges=[rng.choice(('', '=', '-', ':')) for i in range(n)]
 s=atoms[0]+'1'+''.join(e+a for e,a in zip(edges[:-1],atoms[1:]))+edges[-1]+'1'
 try:v=evaluate(s)
 except Exception:v=None
 rows.append([s,v])
print(engine,len(rows),sum(bool(r[1]) for r in rows),flush=True)
with open('/private/tmp/chematic-aromatic-random-'+engine+'.json','w') as f:json.dump(rows,f,separators=(',',':'))
