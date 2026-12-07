import collections,gzip,hashlib,json,time
import chematic,rdkit
from rdkit import Chem,DataStructs,RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*');gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
old={x['source_index']:x for x in map(json.loads,open('/private/tmp/pubchem-common-excluded.jsonl')) if x['source_index']<500000};new={};h=hashlib.sha256();start=time.perf_counter()
with gzip.open('/private/tmp/pubchem-first10m-cids.tsv.gz','rb') as f:
 for i,line in enumerate(f):
  if i==500000:break
  h.update(line);cid,s=line.rstrip(b'\r\n').split(b'\t',1);text=s.decode();reason=None
  try:
   m=Chem.MolFromSmiles(text)
   if m is None:raise ValueError('RDKit returned None')
   rfp=DataStructs.BitVectToBinaryText(gen.GetFingerprint(m));na=m.GetNumAtoms()
  except Exception:reason='rdkit_error'
  if reason is None:
   try:
    cm=chematic.from_smiles(text);cfp=cm.rdkit_ecfp_config(2,2048)
    if cm.atom_count!=na:reason='atom_count_mismatch'
    elif cfp!=rfp:reason='fingerprint_mismatch'
   except Exception:reason='chematic_error'
  if reason:new[i]={'cid':int(cid),'smiles':text,'reason':reason}
fixed=[old[i] for i in sorted(old.keys()-new.keys())];introduced=[new[i] for i in sorted(new.keys()-old.keys())];changed=[{'source_index':i,'old':old[i]['reason'],'new':new[i]['reason'],'cid':new[i]['cid']} for i in sorted(old.keys()&new.keys()) if old[i]['reason']!=new[i]['reason']]
result={'rows':500000,'input_sha256':h.hexdigest(),'rdkit_version':rdkit.__version__,'chematic_version':chematic.__version__,'old_reasons':dict(collections.Counter(x['reason'] for x in old.values())),'new_reasons':dict(collections.Counter(x['reason'] for x in new.values())),'fixed':fixed,'introduced':introduced,'changed':changed,'seconds':time.perf_counter()-start}
open('/private/tmp/pubchem-hetero-comparison.json','w').write(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ('fixed','introduced','changed')}|{'fixed_count':len(fixed),'introduced_count':len(introduced),'changed_count':len(changed)}),flush=True)
