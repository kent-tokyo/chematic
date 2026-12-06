import json,sys,hashlib,platform
from pathlib import Path
import chematic
from rdkit import Chem,RDLogger,rdBase
RDLogger.DisableLog('rdApp.*')
source=Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi').read_bytes(); rows=source.decode().splitlines()[1000:2000];assert len(rows)==1000
out=[]
for i,s in enumerate(rows,1000):
 try:
  src=Chem.MolFromSmiles(s); text=chematic.convert(s,'smi','mol2'); m=Chem.MolFromMol2Block(text)
  out.append({'i':i,'source':Chem.MolToSmiles(src) if src else None,'result':Chem.MolToSmiles(m) if m else None})
 except Exception as e:out.append({'i':i,'error':str(e)})
r={'corpus_sha256':hashlib.sha256(source).hexdigest(),'extension_sha256':hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),'python':sys.version,'platform':platform.platform(),'rdkit':rdBase.rdkitVersion,'rows':out}
Path(sys.argv[1]).write_text(json.dumps(r,sort_keys=True)+'\n')
