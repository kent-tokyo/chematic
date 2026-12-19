import hashlib,json,tempfile,time
from pathlib import Path
import chematic
from chematic.segmented_mapped_snapshot import SegmentedMappedSnapshot
src=Path('scripts/fixtures/chembl_accuracy_corpus_4999.smi')
rows=[line.split()[0] for line in src.read_text().splitlines() if line.strip()][:4000]
assert len(rows)==4000
chunks=[rows[i:i+1000]+['invalid[['] for i in range(0,4000,1000)]
all_rows=sum(chunks,[])
t=time.perf_counter()
with tempfile.TemporaryDirectory() as d:
 segments=[]
 for i,chunk in enumerate(chunks):
  index=chematic.PreparedFingerprintIndex.from_smiles(chunk,fp='ecfp4')
  path=Path(d)/f'{i}.idx';index.save_snapshot(path,portable=True)
  segments.append((path,len(chunk)))
 full=chematic.PreparedFingerprintIndex.from_smiles(all_rows,fp='ecfp4')
 unbound=SegmentedMappedSnapshot(segments,version=chematic.__version__,profile=0)
 manifest=unbound.build_manifest()
 scan=SegmentedMappedSnapshot.from_manifest([path for path,_ in segments],manifest,version=chematic.__version__,profile=0)
 comparisons=0
 for smi in rows[::400]:
  query=chematic.from_smiles(smi).ecfp4()
  for threshold in (0.0,0.5,0.7,1.0):
   for limit in (10,4004):
    actual=scan.search(query,threshold=threshold,limit=limit)
    expected=full.search_threshold(smi,threshold,k=limit)
    if actual!=expected: raise RuntimeError(f'mismatch {smi} {threshold} {limit}')
    comparisons+=1
 print(json.dumps({'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'molecules':len(rows),'input_rows':len(all_rows),'segments':len(chunks),'manifest_bound':True,'rejected':4,'queries':10,'thresholds':[0.0,0.5,0.7,1.0],'limits':[10,4004],'comparisons':comparisons,'mismatches':0,'elapsed_s':time.perf_counter()-t,'version':chematic.__version__}))
