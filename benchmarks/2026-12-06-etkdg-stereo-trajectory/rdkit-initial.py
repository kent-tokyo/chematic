"""Capture public RDKit initial XYZ and bounds for the two documented cases."""
import json
import sys
from pathlib import Path
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdDistGeom

if rdBase.rdkitVersion != '2026.09.3':
    raise SystemExit('requires RDKit 2026.09.3')
RDLogger.DisableLog('rdApp.*')
rows=json.loads(Path(__file__).with_name('cases.json').read_text())['rows']
out=[]
for index in (8,339):
    smiles=next(row['smiles'] for row in rows if row['index']==index)
    mol=Chem.AddHs(Chem.MolFromSmiles(smiles))
    bounds=rdDistGeom.GetMoleculeBoundsMatrix(mol,useMacrocycle14config=True).flatten().tolist()
    options=AllChem.ETKDGv3()
    options.randomSeed=42
    options.maxIterations=1
    options.onlyInitialEmbedding=True
    assert AllChem.EmbedMolecule(mol,options)==0
    out.append({'index':index,'bounds':bounds,'xyz':mol.GetConformer().GetPositions().flatten().tolist()})
Path(sys.argv[1]).write_text(json.dumps(out,separators=(',',':'))+'\n')
