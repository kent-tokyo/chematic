import gzip,hashlib,json,sys
source=gzip.GzipFile(fileobj=sys.stdin.buffer,mode='rb');expected='88249ae056371fdfb063b96f34bd7a8854116c453499bbc0c26ee78233315ec0';prefix=hashlib.sha256()
for i in range(10000000):
 line=source.readline()
 if not line:raise RuntimeError('short source prefix')
 prefix.update(line)
if prefix.hexdigest()!=expected:raise RuntimeError('source prefix changed')
extra=hashlib.sha256();smiles=hashlib.sha256();first=last=None
with open('/private/tmp/pubchem-extra100k.smi','wb') as out,open('/private/tmp/pubchem-extra100k-cids.tsv.gz','wb') as raw:
 with gzip.GzipFile(fileobj=raw,mode='wb',compresslevel=1,mtime=0) as z:
  for i in range(100000):
   line=source.readline()
   if not line:raise RuntimeError('short extra prefix')
   cid,s=line.rstrip(b'\r\n').split(b'\t',1);cid=int(cid)
   if last is not None and cid<=last:raise ValueError('CID order')
   first=cid if first is None else first;last=cid;extra.update(line);z.write(line);b=s+b'\n';smiles.update(b);out.write(b)
metadata={'rows':100000,'first_cid':first,'last_cid':last,'prefix_sha256':prefix.hexdigest(),'extra_raw_sha256':extra.hexdigest(),'smiles_sha256':smiles.hexdigest()};open('/private/tmp/pubchem-extra100k-metadata.json','w').write(json.dumps(metadata,indent=2));print(json.dumps(metadata),flush=True)
