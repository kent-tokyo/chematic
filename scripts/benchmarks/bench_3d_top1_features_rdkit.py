#!/usr/bin/env python3
"""Development data for choosing the first conformer (RDKit only).

For each ligand of a ``fetch_pdb_recent_ligands.py`` SDF: 50 ETKDGv3
conformers (seed 42) from the SMILES, MMFF94 with the distance-dependent
dielectric (ε = 4r, 500 iterations), then per conformer: energies (distance
and constant dielectric, single MMFF terms), radius of gyration, PBF, NPR1/2,
SASA, intramolecular N/O hydrogen-bond contacts, symmetry-aware heavy-atom
RMSD to the crystal pose (``R``) and the pairwise RMSD matrix (``M``).
Writes one JSON line per ligand. Analysis: ``analyze_3d_top1_basin.py``.

Usage: bench_3d_top1_features_rdkit.py SDF OUT.jsonl
"""
import sys,json,multiprocessing as mp,math
from rdkit import Chem,RDLogger
from rdkit.Chem import AllChem,rdMolAlign,rdMolDescriptors as D,rdFreeSASA
from rdkit.Chem import rdForceFieldHelpers as FH
RDLogger.DisableLog('rdApp.*')
TERMS=["Bond","Angle","StretchBend","Oop","Torsion","VdW","Ele"]
def termprops(mol,keep,diel=None):
    p=FH.MMFFGetMoleculeProperties(mol)
    for t in TERMS: getattr(p,"SetMMFF%sTerm"%t)(t==keep)
    if diel: p.SetMMFFDielectricModel(2);p.SetMMFFDielectricConstant(4.0)
    return p
def hbonds(nh,conf,dm):
    don=[a.GetIdx() for a in nh.GetAtoms() if a.GetSymbol() in "NO" and a.GetTotalNumHs()>0]
    acc=[a.GetIdx() for a in nh.GetAtoms() if a.GetSymbol() in "NO"]
    pos=conf.GetPositions();c=0
    for d in don:
        for a in acc:
            if a!=d and dm[d][a]>=4:
                if sum((pos[d][k]-pos[a][k])**2 for k in range(3))<3.2**2: c+=1
    return c
def one(blk):
    ref=Chem.MolFromMolBlock(blk)
    if ref is None: return None
    refh=Chem.RemoveHs(ref);smi=Chem.MolToSmiles(refh)
    mol=Chem.AddHs(Chem.MolFromSmiles(smi))
    p=AllChem.ETKDGv3();p.randomSeed=42
    cids=list(AllChem.EmbedMultipleConfs(mol,50,p))
    if not cids or FH.MMFFGetMoleculeProperties(mol) is None: return None
    pd=FH.MMFFGetMoleculeProperties(mol);pd.SetMMFFDielectricModel(2);pd.SetMMFFDielectricConstant(4.0)
    Ed=[];conv=[]
    for c in cids:
        ff=FH.MMFFGetMoleculeForceField(mol,pd,confId=c);conv.append(ff.Minimize(maxIts=500));Ed.append(ff.CalcEnergy())
    gp=FH.MMFFGetMoleculeProperties(mol)
    Eg=[FH.MMFFGetMoleculeForceField(mol,gp,confId=c).CalcEnergy() for c in cids]
    terms={}
    for t in TERMS:
        pr=termprops(mol,t,diel=(t=="Ele"))
        terms[t]=[FH.MMFFGetMoleculeForceField(mol,pr,confId=c).CalcEnergy() for c in cids]
    nh=Chem.RemoveHs(mol)
    dm=Chem.GetDistanceMatrix(nh)
    R=[rdMolAlign.GetBestRMS(nh,refh,prbId=c,maxMatches=2000) for c in cids]
    rg=[D.CalcRadiusOfGyration(nh,confId=c) for c in cids]
    pbf=[D.CalcPBF(nh,confId=c) for c in cids]
    npr1=[D.CalcNPR1(nh,confId=c) for c in cids];npr2=[D.CalcNPR2(nh,confId=c) for c in cids]
    radii=rdFreeSASA.classifyAtoms(mol)
    sasa=[rdFreeSASA.CalcSASA(mol,radii,confIdx=c) for c in cids]
    hb=[hbonds(nh,nh.GetConformer(c),dm) for c in cids]
    n=len(cids);M=[[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            M[i][j]=M[j][i]=round(rdMolAlign.GetBestRMS(nh,nh,prbId=cids[i],refId=cids[j],maxMatches=50),3)
    return {"name":blk.split('\n')[0],"heavy":nh.GetNumAtoms(),"rot":D.CalcNumRotatableBonds(nh),"Ed":Ed,"Eg":Eg,"conv":conv,"terms":terms,"R":R,"rg":rg,"pbf":pbf,"npr1":npr1,"npr2":npr2,"sasa":sasa,"hb":hb,"M":M}
if __name__=="__main__":
    blks=[b for b in open(sys.argv[1]).read().split("$$$$\n") if b.strip()]
    with mp.Pool(4) as pool, open(sys.argv[2],"w") as f:
        for r in pool.imap(one,blks,chunksize=1):
            if r: f.write(json.dumps(r)+"\n")
