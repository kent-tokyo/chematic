import json,struct
from rdkit import Chem,RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*');gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
targets=[i*1000000 for i in range(10)];selected=[];which=0
with open('/private/tmp/pubchem-common10m.smi') as f,open('/private/tmp/pubchem-common10m-cids.u32','rb') as ids:
 for i,line in enumerate(f):
  if i<targets[which]:continue
  m=Chem.MolFromSmiles(line.strip());heavy=m.GetNumHeavyAtoms();bits=gen.GetFingerprint(m).GetNumOnBits()
  if 20<=heavy<=35 and 40<=bits<=80:
   ids.seek(i*4);cid=struct.unpack('<I',ids.read(4))[0];selected.append({'position':i,'cid':cid,'smiles':line.strip(),'heavy_atoms':heavy,'set_bits':bits});which+=1
   if which==len(targets):break
if len(selected)!=10:raise RuntimeError('could not select ten queries')
open('/private/tmp/pubchem-common10m-queries.json','w').write(json.dumps(selected,indent=2));print(json.dumps([{'position':x['position'],'cid':x['cid'],'heavy_atoms':x['heavy_atoms'],'set_bits':x['set_bits']} for x in selected],indent=2))
