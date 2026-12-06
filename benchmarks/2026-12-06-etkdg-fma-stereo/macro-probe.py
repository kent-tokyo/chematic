import json,sys,importlib.util,hashlib
from pathlib import Path
import numpy as np
import chematic
from rdkit import Chem,RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')
spec=importlib.util.spec_from_file_location('quality','scripts/benchmarks/etkdg_wheel_quality_differential.py');q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
rows=json.loads(Path('benchmarks/2026-12-06-etkdg-stereo-trajectory/cases.json').read_text())['rows'];out=[]
for r in rows:
 smiles=r['smiles'];mol=Chem.AddHs(Chem.MolFromSmiles(smiles));cm=chematic.from_smiles(smiles).add_hydrogens();expected=q.labels(mol)
 assert [a[1] for a in cm.atom_table]==[a.GetAtomicNum() for a in mol.GetAtoms()]
 assert sorted(tuple(sorted(b[:2])) for b in cm.bond_table)==sorted(tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds())
 for limit in (1,0):
  p=AllChem.ETKDGv3();p.randomSeed=42;p.maxIterations=limit;ref=Chem.Mol(mol);status=AllChem.EmbedMolecule(ref,p);row={'index':r['index'],'limit':limit,'rdkit_status':status}
  try:
   xyz=np.asarray(cm.rdkit_embed(random_seed=42,max_iterations=limit));row['status']='ok';row['stereo']=q.compare_labels(expected,q.inferred_labels(mol,xyz))
   if status==0:
    target=np.asarray(ref.GetConformer().GetPositions());heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()!=1];row['unaligned']=float(np.max(np.abs(xyz-target)));row['fixed_rmsd']=q.rmsd(target[heavy],xyz[heavy]);row['symmetry_rmsd'],row['maps'],row['truncated']=q.symmetry_rmsd(mol,target[heavy],xyz[heavy])
  except Exception as e:row['status']='error';row['error']=f'{type(e).__name__}: {e}'
  out.append(row);print(row,flush=True)
ext=Path(__import__('chematic.chematic',fromlist=['']).__file__);Path(sys.argv[1]).write_text(json.dumps({'extension_sha256':hashlib.sha256(ext.read_bytes()).hexdigest(),'rows':out},indent=2)+'\n')
