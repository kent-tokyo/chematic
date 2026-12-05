import json,sys,platform,hashlib
from pathlib import Path
from rdkit import Chem,RDLogger,rdBase
from rdkit.Chem import AllChem
import chematic
RDLogger.DisableLog('rdApp.*');source=Path(sys.argv[1]); engine=sys.argv[2];out=Path(sys.argv[3]);sample=json.loads(source.read_text());rows=[]
for i,r in enumerate(sample['cases']):
 row={'index':r['index'],'smiles':r['smiles']}
 try:
  mol=Chem.AddHs(Chem.MolFromSmiles(r['smiles']));cm=chematic.from_smiles(r['smiles']).add_hydrogens()
  if [a[1] for a in cm.atom_table]!=[a.GetAtomicNum() for a in mol.GetAtoms()]:raise ValueError('atom identities differ')
  if sorted(tuple(sorted(b[:2])) for b in cm.bond_table)!=sorted(tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds()):raise ValueError('connectivity differs')
  if engine=='rdkit':
   p=AllChem.ETKDGv3();p.randomSeed=42;p.maxIterations=1;p.trackFailures=True;status=AllChem.EmbedMolecule(mol,p);row['status']='success' if status==0 else 'failed';row['failure_counts']=list(p.GetFailureCounts())
  elif engine=='chematic':
   try:cm.rdkit_embed(random_seed=42,max_iterations=1);row['status']='success'
   except RuntimeError as e:row['status']='failed';row['error']=str(e)
  else:raise ValueError('unknown engine')
 except Exception as e:row['status']='error';row['error']=f'{type(e).__name__}: {e}'
 rows.append(row)
 if (i+1)%100==0:print('processed',i+1,'/',len(sample['cases']),flush=True)
out.write_text(json.dumps({'python':sys.version,'platform':platform.platform(),'rdkit':rdBase.rdkitVersion,'chematic':chematic.__version__,'chematic_module':chematic.__file__,'sample_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'engine':engine,'seed':42,'max_iterations':1,'rows':rows},separators=(',',':'))+'\n')
print('cases',len(rows),'success',sum(r['status']=='success' for r in rows),'failed',sum(r['status']=='failed' for r in rows),'errors',sum(r['status']=='error' for r in rows))
