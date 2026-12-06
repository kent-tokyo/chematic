import json,collections,sys
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*')
refs={x['i']:x for x in json.load(open('benchmarks/2026-12-06-cip-multiaxis/reference.json'))};diff=json.load(open('benchmarks/2026-12-06-cip-multiaxis/classified.json'));out=[]
for row in diff:
 if row['classification']!='label_missing':continue
 m=Chem.MolFromSmiles(refs[row['i']]['cx']);a,b=map(int,row['bond'].split(','));target=m.GetBondBetweenAtoms(a,b).GetIdx()
 for bond in m.GetBonds():
  if bond.GetIdx()!=target and bond.GetStereo() in (Chem.BondStereo.STEREOATROPCW,Chem.BondStereo.STEREOATROPCCW):bond.SetStereo(Chem.BondStereo.STEREONONE)
 Chem.AssignCIPLabels(m);bond=m.GetBondWithIdx(target);single=bond.GetProp('_CIPCode') if bond.HasProp('_CIPCode') else None
 out.append({'index':row['i'],'bond':row['bond'],'full':row['rdkit'],'without_other_axes':single})
print(collections.Counter(('missing' if x['without_other_axes'] is None else 'same' if x['without_other_axes']==x['full'] else 'different') for x in out));print(json.dumps(out,indent=2));json.dump(out,open(__import__('sys').argv[1],'w'),indent=2,sort_keys=True)
