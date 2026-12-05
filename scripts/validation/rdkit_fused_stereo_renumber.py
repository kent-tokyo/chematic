from rdkit import Chem,RDLogger
from rdkit.Chem import inchi
import chematic,random,json,sys
RDLogger.DisableLog('rdApp.*')
bases=['NN1C(=O)c2c(cc3ccc[c]c3n[C@H]3CC[C@@H](n4cc2c2ccccc24)O3)C1=O', 'NN1C(=O)c2c(cc3ccc[c]c3n[C@@H]3CC[C@H](n4cc2c2ccccc24)O3)C1=O']
rng=random.Random(8741);rows=[]
for group,s in enumerate(bases):
 rd=Chem.MolFromSmiles(s);cm=chematic.from_smiles(s); ref=inchi.MolToInchi(rd)
 orders=[list(range(rd.GetNumAtoms()))]
 for _ in range(24):
  order=list(range(rd.GetNumAtoms()));rng.shuffle(order);orders.append(order)
 for i,order in enumerate(orders):
  expected=inchi.MolToInchi(Chem.RenumberAtoms(rd,order))
  try: got=cm.renumber_atoms(order).standard_inchi;err=None
  except Exception as e: got=None;err=str(e)
  rows.append(dict(group=group,index=i,order=order,original_reference=ref,rdkit=expected,actual=got,error=err))
with open(sys.argv[1],'w') as f:json.dump(rows,f,indent=1)
print('rows',len(rows),'rdkit stable',sum(r['rdkit']==r['original_reference'] for r in rows),'correct',sum(r['actual']==r['original_reference'] for r in rows),'refused',sum(r['actual'] is None for r in rows))
