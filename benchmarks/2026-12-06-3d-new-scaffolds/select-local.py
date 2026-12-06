import hashlib,json,sys
from pathlib import Path
from rdkit import Chem,rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
sys.path.insert(0,'scripts/validation')
from screen_sdf_exposure import records
p=Path('/private/tmp/goal-pdb-new-candidates.sdf')
screen=json.load(open('/private/tmp/goal-pdb-new-screen.json'))
assert hashlib.sha256(p.read_bytes()).hexdigest() == screen['candidate_sha256']
raw=list(records(p.read_bytes()))
assert len(raw)==len(screen['rows'])==40

def key(m):
    m=Chem.MolFromSmiles(Chem.MolToSmiles(m))
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m),isomericSmiles=False)
old={key(m) for m in Chem.SDMolSupplier('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf') if m}
seen=set(); selected=[]; counts={'screened_out':0,'old_scaffold':0,'duplicate_scaffold':0}
for record,row in zip(raw,screen['rows']):
    if row['status']!='unverified': counts['screened_out']+=1; continue
    m=Chem.MolFromMolBlock(record.split(b'$$$$')[0].decode(),removeHs=True)
    if not m: raise RuntimeError('invalid molecule')
    k=key(m)
    if k in old: counts['old_scaffold']+=1; continue
    if k in seen: counts['duplicate_scaffold']+=1; continue
    seen.add(k);selected.append((row['record'],record))
out=Path('/private/tmp/goal-pdb-scaffold-candidates.sdf')
out.write_bytes(b''.join(record for _,record in selected))
result={'rdkit':rdBase.rdkitVersion,'source_sha256':screen['candidate_sha256'],'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'screen_sha256':hashlib.sha256(Path('/private/tmp/goal-pdb-new-screen.json').read_bytes()).hexdigest(),'selected_records':[n for n,_ in selected],'counts':counts}
Path('/private/tmp/goal-pdb-scaffold-selection.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
