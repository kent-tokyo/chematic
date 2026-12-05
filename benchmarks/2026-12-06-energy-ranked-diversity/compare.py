"""Compare ranked pruning against RDKit and score saved development poses."""
import gzip
import hashlib
import json
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem,RDLogger
from rdkit.Chem import rdMolAlign

root=Path(__file__).resolve().parents[2]; prior=root/'benchmarks/2026-12-06-etkdg-v4-platinum-seeds'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):
    with gzip.open(p,'rt') as f:return [json.loads(line) for line in f]
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3':raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
lib=Path(rdkit.__file__).parent/'.dylibs/libRDKitGraphMol.1.dylib'
if sha(lib)!='02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce':raise SystemExit('RDKit library hash mismatch')
RDLogger.DisableLog('rdApp.*')
candidates=load(prior/'candidate.jsonl.gz'); measured=load(prior/'comparison.jsonl.gz'); actual=json.loads(Path(sys.argv[1]).read_text())
if actual['candidate_gzip_sha256']!=sha(prior/'candidate.jsonl.gz') or actual['comparison_gzip_sha256']!=sha(prior/'comparison.jsonl.gz'):raise SystemExit('input hashes do not match')
if len(candidates)!=403 or len(measured)!=403 or len(actual['rows'])!=402:raise SystemExit('expected 402 records')
thresholds=actual['thresholds_A'];stats={str(t):{'matches':0,'mismatch_indices':[],'near_top_k':[0,0,0,0], 'retained_total':0} for t in thresholds}
rows=[]
for n,(source,scored,selected) in enumerate(zip(candidates[1:],measured[1:],actual['rows']),1):
    if source['index']!=scored['index'] or source['index']!=selected['index']:raise ValueError('input identity mismatch')
    mol=Chem.MolFromSmiles(source['smiles']);entries=source['report']['entries']; geometry=scored['candidate'];eligible=selected['eligible']
    expected_eligible=[i for i,e in enumerate(entries) if e['outcome']=='converged' and not geometry[i]['stereo']['inverted'] and not geometry[i]['stereo']['unassigned']]
    if eligible!=expected_eligible:raise ValueError('eligibility mismatch')
    ordered=sorted(eligible,key=lambda i:(entries[i]['energy'],i));mols={}
    for i in ordered:
        m=Chem.Mol(mol);conf=Chem.Conformer(m.GetNumAtoms());conf.Set3D(True)
        for j,p in enumerate(entries[i]['coordinates'][:m.GetNumAtoms()]):conf.SetAtomPosition(j,p)
        m.AddConformer(conf);mols[i]=m
    row={'index':source['index'],'reference':{},'actual':selected['selections']}
    for t in thresholds:
        key=str(t);kept=[]
        for i in ordered:
            if all(rdMolAlign.GetBestRMS(Chem.Mol(mols[i]),Chem.Mol(mols[j]),maxMatches=1000)>=t for j in kept):kept.append(i)
            if len(kept)==4:break
        row['reference'][key]=kept;observed=selected['selections'][key]; s=stats[key]
        if observed==kept:s['matches']+=1
        else:s['mismatch_indices'].append(source['index'])
        s['retained_total']+=len(observed)
        for k in range(1,5):s['near_top_k'][k-1]+=any(geometry[i]['rmsd_A']<=1.0 for i in observed[:k])
    rows.append(row)
    if n%50==0:print(f'{n}/402',flush=True)
report={'rdkit_version':rdkit.__version__,'platform':platform.platform(),'reference_library_sha256':sha(lib),'candidate_sha256':sha(sys.argv[1]),
        'script_sha256':sha(__file__),'stats':stats,'rows':rows}
Path(sys.argv[2]).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
print(json.dumps(stats,indent=2))
