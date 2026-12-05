from rdkit import Chem,RDLogger
from rdkit.Chem import inchi
import chematic,random,json,sys
RDLogger.DisableLog('rdApp.*')
bases=[r'C(/n1:C:ncc1)([se]1c(cccc1)OCC(C)C)=C(/CN(C)C)C',r'C(/n1:C:ncc1)([se]1c(cccc1)OCC(C)C)=C(\CN(C)C)C',r'C(/n1:C:ncc1)([se]1c(cccc1)OC[C@H](C)F)=C(/CN(C)C)C',r'C(/n1:C:ncc1)([se]1c(cccc1)OC[C@@H](C)F)=C(/CN(C)C)C']
rng=random.Random(4207);rows=[]
for group,s in enumerate(bases):
 raw=Chem.MolFromSmiles(s,sanitize=False); ref=Chem.MolFromSmiles(s); ref_inchi=inchi.MolToInchi(ref)
 orders=[list(range(raw.GetNumAtoms()))]
 for _ in range(24):
  order=list(range(raw.GetNumAtoms()));rng.shuffle(order);orders.append(order)
 for i,order in enumerate(orders):
  try:
   text=Chem.MolToSmiles(Chem.RenumberAtoms(raw,order),canonical=False,isomericSmiles=True)
   rd=Chem.MolFromSmiles(text);expected=inchi.MolToInchi(rd) if rd else None
   try: got=chematic.from_smiles(text).standard_inchi;err=None
   except Exception as e: got=None;err=str(e)
  except Exception as e: text='';expected=None;got=None;err=str(e)
  rows.append(dict(group=group,index=i,smiles=text,original_reference=ref_inchi,rdkit=expected,actual=got,error=err))
with open(sys.argv[1],'w') as f:json.dump(rows,f,indent=1)
print('rows',len(rows),'RDKit same identity',sum(r['rdkit']==r['original_reference'] for r in rows),'candidate same',sum(r['actual']==r['original_reference'] for r in rows),'refused',sum(r['actual'] is None for r in rows))
