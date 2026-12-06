import argparse,json,time,hashlib,sys
from pathlib import Path
from rdkit import Chem,RDLogger,rdBase
from rdkit.Chem import AllChem
import chematic
RDLogger.DisableLog('rdApp.*')
parser=argparse.ArgumentParser(description='Probe RDKit-generated CXSMILES coordinates and hand-selected waves')
parser.add_argument('--corpus',type=Path,required=True)
parser.add_argument('--triage',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
corpus=args.corpus.read_text().splitlines()
raw=json.loads(args.triage.read_text())
indices=[r['i'] for r in raw['rows'] if r['result']=='identity_mismatch'][:24]
rows=[]
for idx in indices:
 t=time.monotonic(); orig=Chem.MolFromSmiles(corpus[idx]); row={'i':idx}
 if not orig or orig.GetNumHeavyAtoms()>45: row['status']='too_large_or_invalid';rows.append(row);continue
 base=Chem.MolToSmiles(orig,canonical=False); norm=Chem.MolFromSmiles(base)
 unknown=[x for x in Chem.FindPotentialStereo(norm) if x.specified==Chem.StereoSpecified.Unspecified]
 if not unknown or any(x.type!=Chem.StereoType.Atom_Tetrahedral for x in unknown):row['status']='unsupported_unknown_type';rows.append(row);continue
 m=Chem.AddHs(norm)
 if AllChem.EmbedMolecule(m,randomSeed=42,maxAttempts=100)!=0:row['status']='embed_failed';rows.append(row);continue
 m=Chem.RemoveHs(m); cx=Chem.MolToCXSmiles(m,canonical=False)
 if cx.split(' |')[0]!=base:row['status']='smiles_order_changed';rows.append(row);continue
 reserved=set()
 import re
 for block in re.finditer(r'w[UD]:([^|]+)',cx):
  part=block.group(1).split(',');
  for p in part:
   if re.fullmatch(r'\d+\.\d+',p):reserved.add(int(p.split('.')[1]))
   else:break
 waves=[]
 for item in unknown:
  center=item.centeredOn; options=[b.GetIdx() for b in m.GetAtomWithIdx(center).GetBonds() if b.GetBondType()==Chem.BondType.SINGLE and b.GetIdx() not in reserved]
  if not options:break
  choice=options[0];reserved.add(choice);waves.append(f'{center}.{choice}')
 if len(waves)!=len(unknown):row['status']='no_available_wave_bond';rows.append(row);continue
 cx=cx[:-1]+',w:'+','.join(waves)+'|'; expected=Chem.MolToSmiles(orig)
 direct=Chem.MolFromSmiles(cx)
 if not direct or Chem.MolToSmiles(direct)!=expected:row['status']='rdkit_input_not_exact';rows.append(row);continue
 try:
  out=chematic.normalize_cxsmiles_wavy_checked(cx); reread=Chem.MolFromSmiles(out)
  row['status']='returned';row['exact']=bool(reread) and Chem.MolToSmiles(reread)==expected;row['conformers']=reread.GetNumConformers() if reread else 0
  matches=reread.GetSubstructMatches(direct,uniquify=False,useChirality=True,maxMatches=1000) if reread else ()
  if matches and reread.GetNumConformers():
   row['best_max_coordinate_difference']=min(max(abs(direct.GetConformer().GetAtomPosition(i)[d]-reread.GetConformer().GetAtomPosition(j)[d]) for i,j in enumerate(match) for d in range(3)) for match in matches)
  row['has_wedge']='wU:' in cx or 'wD:' in cx
 except Exception as e:row['status']='rejected';row['error']=str(e)
 row['seconds']=round(time.monotonic()-t,3);rows.append(row);print(idx,row,flush=True)
result={'rdkit':rdBase.rdkitVersion,'python':sys.version,'corpus_sha256':hashlib.sha256(args.corpus.read_bytes()).hexdigest(),'triage_sha256':hashlib.sha256(args.triage.read_bytes()).hexdigest(),'extension_sha256':hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),'note':'first 24 exposed identity failures; RDKit generates coordinates and hand-selected wavy bonds; excludes RDKit inputs not returning exact canonical isomeric smiles; same-reader verification only','rows':rows,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
args.output.write_text(json.dumps(result,indent=2)+'\n')
