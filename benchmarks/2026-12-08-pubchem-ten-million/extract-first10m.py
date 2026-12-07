import gzip,hashlib,json,os,shutil,sys
source=gzip.GzipFile(fileobj=sys.stdin.buffer,mode='rb')
raw_hash=hashlib.sha256();smiles_hash=hashlib.sha256();last_id=0;first_id=None
with open('/private/tmp/pubchem-first10m.smi','wb') as smi, open('/private/tmp/pubchem-first10m-cids.tsv.gz','wb') as compressed:
 with gzip.GzipFile(fileobj=compressed,mode='wb',compresslevel=1,mtime=0) as ids:
  for count in range(1,10000001):
   line=source.readline()
   if not line:raise RuntimeError(f'source ended after {count-1} rows')
   cid,s=line.rstrip(b'\r\n').split(b'\t',1);cid=int(cid)
   if cid<=last_id:raise ValueError(f'CID order at row {count}: {cid} after {last_id}')
   if first_id is None:first_id=cid
   last_id=cid;raw_hash.update(line);ids.write(line);out=s+b'\n';smiles_hash.update(out);smi.write(out)
   if count%1000000==0:
    smi.flush();ids.flush();free=shutil.disk_usage('/private/tmp').free
    print(json.dumps({'rows':count,'last_cid':last_id,'disk_free_bytes':free,'smiles_bytes':smi.tell(),'cid_gzip_bytes':compressed.tell()}),flush=True)
    if free<2*1024**3:raise RuntimeError('stopped to retain 2 GiB free disk space')
metadata={'rows':count,'first_cid':first_id,'last_cid':last_id,'source_prefix_sha256':raw_hash.hexdigest(),'smiles_sha256':smiles_hash.hexdigest(),'source_url':'https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz','source_note':'first ten million CID records; different CIDs do not guarantee distinct SMILES'}
open('/private/tmp/pubchem-first10m-metadata.json','w').write(json.dumps(metadata,indent=2));print(json.dumps(metadata),flush=True)
