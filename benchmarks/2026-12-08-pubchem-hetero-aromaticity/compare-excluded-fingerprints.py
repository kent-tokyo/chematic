import json
import chematic
from rdkit import Chem,DataStructs,RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*');g=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
cases=[x for x in map(json.loads,open('/private/tmp/pubchem-common-excluded.jsonl')) if x['reason']=='fingerprint_mismatch'];fixed=[];remaining=[];errors=[]
for x in cases:
 try:
  r=Chem.MolFromSmiles(x['smiles']);a=DataStructs.BitVectToBinaryText(g.GetFingerprint(r));m=chematic.from_smiles(x['smiles']);b=m.rdkit_ecfp_config(2,2048)
  (fixed if a==b and m.atom_count==r.GetNumAtoms() else remaining).append(x)
 except Exception as e:errors.append({'cid':x['cid'],'type':type(e).__name__,'error':str(e)})
result={'total_cases':len(cases),'fixed':fixed,'remaining':remaining,'errors':errors};open('/private/tmp/pubchem-hetero-excluded-comparison.json','w').write(json.dumps(result,indent=2));print(json.dumps({'total':len(cases),'fixed':len(fixed),'remaining':len(remaining),'errors':len(errors)}))
