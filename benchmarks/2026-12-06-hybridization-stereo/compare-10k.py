import json,collections,sys
from pathlib import Path
import chematic
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*')
queries=[Chem.MolFromSmarts('[*^%s]'%i) for i in range(6)]
counts=collections.Counter();bad=[]
for i,line in enumerate(Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi').read_text().splitlines()):
 r=Chem.MolFromSmiles(line.split()[0]);
 if r is None:counts['rdkit_rejected']+=1;continue
 smi=Chem.MolToSmiles(r,isomericSmiles=True);r=Chem.MolFromSmiles(smi)
 try:
  c=chematic.from_smiles(smi)
  if c.atom_count!=r.GetNumAtoms():counts['atom_count_mismatch']+=1;continue
  mismatches=[]
  for code,query in enumerate(queries):
   want=sorted(x[0] for x in r.GetSubstructMatches(query,uniquify=False));got=sorted(x[0] for x in c.find_matches('[*^%s]'%code))
   if want!=got:mismatches.append({'code':code,'want':want,'got':got})
  counts['compared']+=1
  if mismatches:bad.append({'index':i,'smiles':smi,'mismatches':mismatches});counts['different']+=1
 except Exception as e:counts['error']+=1;bad.append({'index':i,'error':str(e)})
Path(sys.argv[1]).write_text(json.dumps({'counts':counts,'cases':bad},indent=2,sort_keys=True)+'\n');print(dict(counts),flush=True)
