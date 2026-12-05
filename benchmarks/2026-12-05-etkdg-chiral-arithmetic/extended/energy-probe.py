import hashlib,json,math,platform,sys
from pathlib import Path
import chematic
from rdkit import Chem,rdBase,RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')
arm, ref_path, output = sys.argv[1:]
source=Path(ref_path)
rows=json.loads(source.read_text())['cases']
results=[]
for n,r in enumerate(rows):
    entry={'index':r['index'],'smiles':r['smiles']}
    try:
        mol=Chem.AddHs(Chem.MolFromSmiles(r['smiles']))
        cm=chematic.from_smiles(r['smiles']).add_hydrogens()
        assert [a[1] for a in cm.atom_table] == [a.GetAtomicNum() for a in mol.GetAtoms()]
        assert sorted(tuple(sorted((b[0],b[1]))) for b in cm.bond_table)==sorted(tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds())
        props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
        if props is None:
            entry['status']='no_mmff_parameters'; results.append(entry);continue
        if arm=='base':
            params=AllChem.ETKDGv3();params.randomSeed=42
            if AllChem.EmbedMolecule(mol,params)!=0:raise ValueError('rdkit embedding failed')
            entry['rdkit_energy']=AllChem.MMFFGetMoleculeForceField(mol,props).CalcEnergy()
        coords=cm.rdkit_embed(random_seed=42)
        assert len(coords)==mol.GetNumAtoms() and all(len(p)==3 and all(math.isfinite(x) for x in p) for p in coords)
        mol.RemoveAllConformers();conf=Chem.Conformer(len(coords))
        for i,p in enumerate(coords):conf.SetAtomPosition(i,tuple(p))
        mol.AddConformer(conf,assignId=True)
        entry['energy']=AllChem.MMFFGetMoleculeForceField(mol,props).CalcEnergy()
        assert math.isfinite(entry['energy']) and (arm!='base' or math.isfinite(entry['rdkit_energy']))
        entry['status']='ok'
    except Exception as e:entry['status']='error';entry['error']=f'{type(e).__name__}: {e}'
    results.append(entry)
    if n%100==0:print(arm,Path(ref_path).name,n,flush=True)
out={'arm':arm,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'rdkit':rdBase.rdkitVersion,'chematic':chematic.__version__,'python':sys.version,'platform':platform.platform(),'results':results}
Path(output).write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
print('done',arm,len(results),sum(r['status']=='ok' for r in results),flush=True)
