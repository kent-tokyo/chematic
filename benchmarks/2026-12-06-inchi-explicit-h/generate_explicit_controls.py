import json,sys
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*');out=[]
for s in open('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'):
 m=Chem.MolFromSmiles(s.strip())
 if m is None:continue
 h=Chem.MolToSmiles(Chem.AddHs(m),canonical=False);p=Chem.MolFromSmiles(h)
 if p is None:continue
 z=Chem.MolToInchi(p)
 if z:out.append({'smiles':h,'rdkit':z})
 if len(out)==200:break
json.dump(out,open(sys.argv[1],'w'),sort_keys=True)
print('controls',len(out))
