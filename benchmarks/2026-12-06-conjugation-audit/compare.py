import collections, json, subprocess, sys
from pathlib import Path
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
counts=collections.Counter(); records={}
for index,line in enumerate(Path(sys.argv[1]).read_text().splitlines()):
    mol=Chem.MolFromSmiles(line.split()[0])
    if mol is None:
        counts['rdkit_rejected']+=1; continue
    smiles=Chem.MolToSmiles(mol,isomericSmiles=True)
    mol=Chem.MolFromSmiles(smiles)
    if mol is None:
        counts['canonical_rejected']+=1; continue
    atoms=[a.GetAtomicNum() for a in mol.GetAtoms()]
    edges={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))):b.GetIsConjugated() for b in mol.GetBonds()}
    records[index]=(smiles,atoms,edges)
data=''.join(f'{i}\t{s}\n' for i,(s,_,_) in records.items())
proc=subprocess.run([sys.argv[3]],input=data,text=True,capture_output=True,check=True)
cases=[]
for line in proc.stdout.splitlines():
    index,atom_line,bond_line=line.split('\t',2); index=int(index)
    smiles,atoms,edges=records[index]
    if atom_line=='ERROR': counts['chematic_rejected']+=1; continue
    got_atoms=[int(x) for x in atom_line.split(',')] if atom_line else []
    got_edges={}
    if bond_line:
        for spec in bond_line.split(';'):
            a,b,v=map(int,spec.split(',')); got_edges[(a,b)]=bool(v)
    if atoms!=got_atoms or set(edges)!=set(got_edges): counts['graph_mismatch']+=1; continue
    counts['compared']+=1
    mismatch=[[*k,edges[k],got_edges[k]] for k in edges if edges[k]!=got_edges[k]]
    if mismatch:
        counts['different']+=1
        cases.append({'index':index,'smiles':smiles,'bonds':mismatch})
Path(sys.argv[2]).write_text(json.dumps({'counts':counts,'cases':cases},indent=2)+'\n')
print(dict(counts));print('examples',cases[:4])
