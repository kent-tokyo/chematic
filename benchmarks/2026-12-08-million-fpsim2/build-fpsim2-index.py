from FPSim2.io import create_db_file
from pathlib import Path
import hashlib,json,resource,time
src=Path('/private/tmp/chembl36-first-million.smi');dest=Path('/private/tmp/fpsim2-million.h5')
def source():
 with src.open() as f:
  for i,s in enumerate(f,1):yield (s.strip(),i)
t=time.perf_counter();create_db_file(source(),str(dest),'smiles','Morgan',{'radius':2,'fpSize':2048});elapsed=time.perf_counter()-t
from FPSim2 import FPSim2Engine
engine=FPSim2Engine(str(dest));count=len(engine.fps)
print(json.dumps({'rows':count,'build_seconds':elapsed,'database_bytes':dest.stat().st_size,'peak_rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'database_sha256':hashlib.file_digest(dest.open('rb'),'sha256').hexdigest()}))
