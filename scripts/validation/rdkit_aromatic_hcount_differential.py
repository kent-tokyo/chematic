import json,sys
from pathlib import Path
from rdkit import Chem,RDLogger
import chematic
RDLogger.DisableLog('rdApp.*')
rows=[]
for idx,line in enumerate(Path(sys.argv[1]).read_text().splitlines()):
 s=line.split()[0]
 try:
  reference=Chem.MolFromSmiles(s)
  if reference is None: rows.append({'index':idx,'status':'rdkit_parse'});continue
  actual=chematic.from_smiles(s)
  source_atoms=[x[1] for x in actual.atom_table]
  reference_atoms=[a.GetAtomicNum() for a in reference.GetAtoms()]
  source_edges=sorted(tuple(sorted((x[0],x[1]))) for x in actual.bond_table)
  reference_edges=sorted(tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in reference.GetBonds())
  if source_atoms!=reference_atoms or source_edges!=reference_edges:
   rows.append({'index':idx,'status':'graph_mismatch'});continue
  rdkit_h=[a.GetNumImplicitHs()+a.GetNumExplicitHs() for a in reference.GetAtoms()]
  chematic_h=list(actual.implicit_hcount_per_atom())
  try: ecfp=actual.rdkit_ecfp4().hex(); fp_error=None
  except Exception as e: ecfp=None;fp_error=str(e)
  rows.append({'index':idx,'status':'ok','rdkit':rdkit_h,'actual':chematic_h,'fingerprint':ecfp,'fp_error':fp_error})
 except Exception as e:rows.append({'index':idx,'status':'error','error':str(e)})
with open(sys.argv[2],'w') as f:json.dump(rows,f,separators=(',',':'))
valid=[r for r in rows if r['status']=='ok']
print('rows',len(rows),'graphs',len(valid),'matching molecules',sum(r['actual']==r['rdkit'] for r in valid),'mismatched atoms',sum(x!=y for r in valid for x,y in zip(r['actual'],r['rdkit'])))
