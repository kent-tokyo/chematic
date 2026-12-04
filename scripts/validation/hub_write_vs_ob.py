#!/usr/bin/env python3
"""Write each reference SDF record to format F with chematic and with Open
Babel, read both files with Open Babel, and score against the reference."""
import subprocess, sys, os, glob
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HUB = os.environ.get("HUB_CONVERT", "target/release/examples/hub_convert")
OB = os.environ.get("OBABEL", "obabel")
gen = sys.argv[1]; fmts = sys.argv[2].split(",")
def norm(smi):
    m = Chem.MolFromSmiles(smi.split("\t")[0].strip()) if smi.strip() else None
    return Chem.MolToSmiles(m) if m else "BAD"
def run(cmd, **kw):
    try: return subprocess.run(cmd, capture_output=True, text=True, timeout=60, **kw).stdout
    except subprocess.TimeoutExpired: return ""
mols = sorted(p for p in glob.glob(f"{gen}/*.sdf") if ".hub." not in p)
ref = {p: norm(run([OB, "-isdf", p, "-ocan"])) for p in mols}
for fmt in fmts:
    h = o = 0
    for p in mols:
        hp = p[:-4] + ".hub." + fmt
        open(hp, "w").write(run([HUB, "sdf", fmt, p]))
        h += norm(run([OB, "-i" + fmt, hp, "-ocan"])) == ref[p]
        op = p[:-4] + "." + fmt
        if not os.path.exists(op):
            run([OB, "-isdf", p, "-o" + fmt, "-O", op])
        o += os.path.exists(op) and norm(run([OB, "-i" + fmt, op, "-ocan"])) == ref[p]
    print(f"{fmt}: written by chematic {h}/{len(mols)}, written by openbabel {o}/{len(mols)} (both read by openbabel)")
