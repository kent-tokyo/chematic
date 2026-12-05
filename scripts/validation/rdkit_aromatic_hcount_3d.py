import chematic,json,sys,math
import numpy as np
from rdkit import Chem,RDLogger
from rdkit.Chem import AllChem,rdCIPLabeler
RDLogger.DisableLog('rdApp.*')
cases=['c1cc-ncc1','c1cc-pcc1','c1ccccc1','[nH]1cccc1','NN1C(=O)c2c(cc3ccc[c]c3n[C@H]3CC[C@@H](n4cc2c2ccccc24)O3)C1=O']
rows=[]
for s in cases:
 rm=Chem.AddHs(Chem.MolFromSmiles(s));cm=chematic.from_smiles(s).add_hydrogens()
 re=[a.GetAtomicNum() for a in rm.GetAtoms()];ce=[a[1] for a in cm.atom_table]
 rb=sorted(tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in rm.GetBonds());cb=sorted(tuple(sorted((b[0],b[1]))) for b in cm.bond_table)
 rdCIPLabeler.AssignCIPLabels(rm);expected={str(a.GetIdx()):a.GetProp('_CIPCode') for a in rm.GetAtoms() if a.HasProp('_CIPCode')}
 result={'smiles':s,'rdkit_atoms':len(re),'chematic_atoms':len(ce),'same_elements':re==ce,'same_connectivity':rb==cb,'expected_cip':expected}
 result['rdkit_status']=AllChem.EmbedMolecule(rm,randomSeed=42)
 try:
  xyz=cm.rdkit_embed(random_seed=42);result['chematic_status']='ok'
  if result['rdkit_status']==0 and re==ce and rb==cb:
   rd=np.array(rm.GetConformer().GetPositions());cv=np.array(xyz);result['max_coordinate_delta_angstrom']=float(np.max(np.abs(rd-cv)))
   a=cv-cv.mean(axis=0);b=rd-rd.mean(axis=0);u,_,v=np.linalg.svd(a.T@b);flip=np.eye(3);flip[2,2]=-1 if np.linalg.det(u@v)<0 else 1;result['fixed_index_rmsd_angstrom']=float(np.sqrt(np.mean(np.sum((a@u@flip@v-b)**2,axis=1))))
   conf=Chem.Conformer(len(xyz))
   for i,p in enumerate(xyz):conf.SetAtomPosition(i,tuple(p))
   probe=Chem.Mol(rm);probe.RemoveAllConformers();probe.AddConformer(conf);Chem.RemoveStereochemistry(probe);Chem.AssignAtomChiralTagsFromStructure(probe,replaceExistingTags=True);Chem.AssignStereochemistry(probe,force=True,cleanIt=True);rdCIPLabeler.AssignCIPLabels(probe)
   result['inferred_expected_cip']={i:probe.GetAtomWithIdx(int(i)).GetProp('_CIPCode') if probe.GetAtomWithIdx(int(i)).HasProp('_CIPCode') else None for i in expected}
 except Exception as exc:result['chematic_status']='error';result['error']=str(exc)
 rows.append(result)
with open(sys.argv[1],'w') as f:json.dump(rows,f,indent=2)
for r in rows:print(r)
