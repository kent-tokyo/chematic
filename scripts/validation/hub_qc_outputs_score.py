#!/usr/bin/env python3
"""Score chematic and Open Babel on cclib regression outputs (run from cclib data/)."""
import subprocess, sys, os
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
H=os.environ.get("HUB_CONVERT", "target/release/examples/hub_convert"); OB=os.environ.get("OBABEL", "obabel")
REF={"dvb":"C=Cc1ccc(C=C)cc1","water":"O","h2o":"O","benzene":"c1ccccc1","formaldehyde":"C=O","o2":"O=O"}
def norm(s):
    m=Chem.MolFromSmiles(s.split("\t")[0].strip()) if s.strip() else None
    return Chem.MolToSmiles(m) if m else None
def ref(path):
    b=os.path.basename(path).lower()
    for k,v in REF.items():
        if b.startswith(k): return Chem.MolToSmiles(Chem.MolFromSmiles(v))
import glob
groups={"mopout":glob.glob("MOPAC/*.out"),"dallog":glob.glob("DALTON/*/*.out"),"gukout":glob.glob("GAMESS-UK/*/*.out"),"psi4":glob.glob("Psi4/*/*.out"),"molcas":glob.glob("Molcas/*/*.out"),"xtbout":glob.glob("XTB/*/*/*.out")}
for fmt,files in groups.items():
    n=h=o=0
    for f in files:
        r=ref(f)
        if not r: continue
        n+=1
        hs=subprocess.run([H,fmt,"can",f],capture_output=True,text=True,timeout=60).stdout.splitlines()
        h+= bool(hs) and norm(hs[-1])==r
        try: os_=subprocess.run([OB,"-i"+fmt,f,"-ocan"],capture_output=True,text=True,timeout=60).stdout.splitlines()
        except Exception: os_=[]
        o+= bool(os_) and norm(os_[-1])==r
    print(f"{fmt}: {n} files with a known molecule; chematic {h}, openbabel {o}")
