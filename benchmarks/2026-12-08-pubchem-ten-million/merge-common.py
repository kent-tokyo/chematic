import collections,gzip,hashlib,json,os,struct,time
N=10000000;metas=[json.load(open(f'/private/tmp/pubchem-chunk-{i}.json')) for i in range(4)]
for i,m in enumerate(metas):
 assert m['block']==i and m['source_start']==i*2525000 and m['source_end']==(i+1)*2525000
 for suffix,field in [('smi','smiles_sha256'),('cids.u32','cid_u32_le_sha256')]:
  with open(f'/private/tmp/pubchem-chunk-{i}.{suffix}','rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
  assert actual==m[field],(i,suffix)
assert sum(m['accepted'] for m in metas)>=N
n=0;smiles_hash=hashlib.sha256();cid_hash=hashlib.sha256();last_cid=0;start=time.perf_counter()
with open('/private/tmp/pubchem-common10m.smi.part','wb',buffering=1024*1024) as out,open('/private/tmp/pubchem-common10m-cids.u32.part','wb',buffering=1024*1024) as ids:
 for i,m in enumerate(metas):
  with open(f'/private/tmp/pubchem-chunk-{i}.smi','rb',buffering=1024*1024) as src,open(f'/private/tmp/pubchem-chunk-{i}.cids.u32','rb',buffering=1024*1024) as cids:
   for line in src:
    c=cids.read(4)
    if len(c)!=4:raise RuntimeError('short CID map')
    cid=struct.unpack('<I',c)[0]
    if cid<=last_cid:raise RuntimeError('CID order')
    last_cid=cid;out.write(line);ids.write(c);smiles_hash.update(line);cid_hash.update(c);n+=1
    if n%1000000==0:print(json.dumps({'merged':n,'last_cid':cid,'seconds':round(time.perf_counter()-start,1)}),flush=True)
    if n==N:break
  if n==N:break
assert n==N
counts=collections.Counter();excluded_count=0
with open('/private/tmp/pubchem-common-excluded.jsonl.part','w') as out:
 for i in range(4):
  with open(f'/private/tmp/pubchem-chunk-{i}.excluded.jsonl') as f:
   for line in f:
    entry=json.loads(line)
    if entry['cid']<=last_cid:out.write(line);counts[entry['reason']]+=1;excluded_count+=1
source_hash=hashlib.sha256();scanned=0;last=0;found=False
for path in ['/private/tmp/pubchem-first10m-cids.tsv.gz','/private/tmp/pubchem-extra100k-cids.tsv.gz']:
 with gzip.open(path,'rb') as f:
  for line in f:
   cid=int(line.split(b'\t',1)[0]);assert cid>last;last=cid;source_hash.update(line);scanned+=1
   if cid==last_cid:found=True;break
 if found:break
assert found and scanned==n+excluded_count,(found,scanned,n,excluded_count)
for src,dst in [('/private/tmp/pubchem-common10m.smi.part','/private/tmp/pubchem-common10m.smi'),('/private/tmp/pubchem-common10m-cids.u32.part','/private/tmp/pubchem-common10m-cids.u32'),('/private/tmp/pubchem-common-excluded.jsonl.part','/private/tmp/pubchem-common-excluded.jsonl')]:os.rename(src,dst)
metadata={'accepted':n,'source_rows_scanned':scanned,'last_cid':last_cid,'excluded':dict(counts),'source_scanned_sha256':source_hash.hexdigest(),'smiles_sha256':smiles_hash.hexdigest(),'cid_u32_le_sha256':cid_hash.hexdigest(),'rdkit_version':metas[0]['rdkit_version'],'chematic_version':metas[0]['chematic_version'],'fingerprint':'Morgan radius 2, 2048 bit, no chirality','chunks':metas,'merge_seconds':time.perf_counter()-start}
open('/private/tmp/pubchem-common10m-metadata.json','w').write(json.dumps(metadata,indent=2));print(json.dumps({k:v for k,v in metadata.items() if k!='chunks'}),flush=True)
