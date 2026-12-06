import json
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*')
out=[]
for i,line in enumerate(open('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi')):
 s=line.strip();m=Chem.MolFromSmiles(s)
 if m is None:continue
 axes=[b for b in m.GetBonds() if not b.IsInRing() and b.GetBeginAtom().GetIsAromatic() and b.GetEndAtom().GetIsAromatic() and b.GetBondType()==Chem.BondType.SINGLE]
 if len(axes)<2:continue
 for b in axes:b.SetStereo(Chem.BondStereo.STEREOATROPCW)
 cx=Chem.MolToCXSmiles(m,canonical=False)
 m2=Chem.MolFromSmiles(cx)
 if m2 is None:continue
 Chem.AssignCIPLabels(m2)
 labels={','.join(map(str,sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx())))):b.GetProp('_CIPCode') for b in m2.GetBonds() if b.HasProp('_CIPCode') and b.GetProp('_CIPCode') in ('P','M','p','m')}
 if labels and 'wU:' in cx:out.append({'i':i,'smiles':s,'cx':cx,'labels':labels,'axes':len(axes)})
open(__import__('sys').argv[1],'w').write(json.dumps(out,sort_keys=True)+'\n')
print('molecules',len(out),'labels',sum(len(x['labels']) for x in out))
