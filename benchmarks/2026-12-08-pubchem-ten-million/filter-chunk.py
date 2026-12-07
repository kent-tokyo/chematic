import collections,gzip,hashlib,json,os,struct,sys,time
import chematic,rdkit
from rdkit import Chem,DataStructs,RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*');gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
block=int(sys.argv[1]);start=block*2525000;end=(block+1)*2525000;prefix=f'/private/tmp/pubchem-chunk-{block}';source_index=-1;n=seen=0;counts=collections.Counter();src_hash=hashlib.sha256();smi_hash=hashlib.sha256();cid_hash=hashlib.sha256();t=time.perf_counter();last_cid=0;done=False
with open(prefix+'.smi','wb',buffering=1024*1024) as out,open(prefix+'.cids.u32','wb',buffering=1024*1024) as ids,open(prefix+'.excluded.jsonl','w',buffering=1024*1024) as excluded:
 for path in ['/private/tmp/pubchem-first10m-cids.tsv.gz','/private/tmp/pubchem-extra100k-cids.tsv.gz']:
  with gzip.open(path,'rb') as src:
   for line in src:
    source_index+=1
    if source_index<start:continue
    if source_index>=end:done=True;break
    seen+=1;src_hash.update(line);cid_b,smi=line.rstrip(b'\r\n').split(b'\t',1);cid=int(cid_b)
    if cid<=last_cid:raise RuntimeError('source CID is not strictly increasing')
    last_cid=cid;text=smi.decode('utf-8');reason=None;details={}
    try:
     mol=Chem.MolFromSmiles(text)
     if mol is None:raise ValueError('RDKit returned None')
     rfp=DataStructs.BitVectToBinaryText(gen.GetFingerprint(mol));n_atoms=mol.GetNumAtoms()
    except Exception as e:reason='rdkit_error';details={'error_type':type(e).__name__,'error':str(e)[:300]}
    if reason is None:
     try:
      cm=chematic.from_smiles(text);cfp=cm.rdkit_ecfp_config(2,2048)
      if cm.atom_count!=n_atoms:reason='atom_count_mismatch';details={'rdkit_atoms':n_atoms,'chematic_atoms':cm.atom_count}
      elif cfp!=rfp:reason='fingerprint_mismatch';details={'rdkit_sha256':hashlib.sha256(rfp).hexdigest(),'chematic_sha256':hashlib.sha256(cfp).hexdigest()}
     except Exception as e:reason='chematic_error';details={'error_type':type(e).__name__,'error':str(e)[:300]}
    if reason:
     counts[reason]+=1;excluded.write(json.dumps({'source_index':source_index,'cid':cid,'smiles':text,'reason':reason,**details})+'\n')
    else:
     b=smi+b'\n';c=struct.pack('<I',cid);out.write(b);ids.write(c);smi_hash.update(b);cid_hash.update(c);n+=1
    if seen%500000==0:
     out.flush();ids.flush();excluded.flush();print(json.dumps({'block':block,'seen':seen,'accepted':n,'excluded':dict(counts),'seconds':round(time.perf_counter()-t,1)}),flush=True)
  if done:break
if seen!=end-start:raise RuntimeError(f'block {block} ended after {seen} rows, expected {end-start}')
metadata={'block':block,'source_start':start,'source_end':end,'seen':seen,'accepted':n,'last_cid':last_cid,'excluded':dict(counts),'source_sha256':src_hash.hexdigest(),'smiles_sha256':smi_hash.hexdigest(),'cid_u32_le_sha256':cid_hash.hexdigest(),'rdkit_version':rdkit.__version__,'chematic_version':chematic.__version__,'seconds':time.perf_counter()-t}
open(prefix+'.json','w').write(json.dumps(metadata,indent=2));print(json.dumps(metadata),flush=True)
