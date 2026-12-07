import gzip,hashlib,json,resource,time
from FPSim2.io import create_db_file
import rdkit,FPSim2,tables
src='/private/tmp/pubchem-common10m.smi.gz';dest='/private/tmp/pubchem-common10m-fpsim2.h5'
def source():
 with gzip.open(src,'rt') as f:
  for i,s in enumerate(f,1):
   if i%1000000==0:print(json.dumps({'input_rows':i,'seconds':round(time.perf_counter()-started,1)}),flush=True)
   yield (s.strip(),i)
started=time.perf_counter();create_db_file(source(),dest,'smiles','Morgan',{'radius':2,'fpSize':2048});elapsed=time.perf_counter()-started
with tables.open_file(dest,'r') as h5:count=h5.root.fps.nrows
if count!=10000000:raise RuntimeError(f'FPSim2 indexed {count} rows, not 10000000')
with open(dest,'rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
metadata={'rows':count,'build_seconds':elapsed,'bytes':__import__('os').path.getsize(dest),'sha256':sha,'peak_rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'rdkit':rdkit.__version__,'fpsim2':FPSim2.__version__}
open('/private/tmp/pubchem-fpsim2-10m-metadata.json','w').write(json.dumps(metadata,indent=2));print(json.dumps(metadata),flush=True)
