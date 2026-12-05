import json,sys
from pathlib import Path
from rdkit import Chem,RDLogger
from rdkit.Chem import inchi
import chematic
RDLogger.DisableLog('rdApp.*')
rows=[]
for i,line in enumerate(Path(sys.argv[1]).read_text().splitlines()):
 s=line.split()[0]
 try:
  mol=Chem.MolFromSmiles(s)
  want=inchi.MolToInchi(mol) if mol else None
 except Exception: want=None
 try: actual=chematic.from_smiles(s).standard_inchi; err=None
 except Exception as e: actual=None;err=type(e).__name__+': '+str(e)
 rows.append({'index':i,'smiles':s,'rdkit':want,'actual':actual,'error':err})
json.dump(rows,open(sys.argv[2],'w'),separators=(',',':'))
print('rows',len(rows),'rdkit success',sum(bool(x['rdkit']) for x in rows),'exact',sum(bool(x['rdkit']) and x['actual']==x['rdkit'] for x in rows),'refused',sum(bool(x['rdkit']) and x['actual'] is None for x in rows))
