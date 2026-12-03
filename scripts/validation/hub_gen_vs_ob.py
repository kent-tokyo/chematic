#!/usr/bin/env python3
"""Write each reference molecule with Open Babel to format F, read it back with
chematic's hub and with Open Babel, and score both against the reference
SMILES (Open Babel's canonical SMILES of the source SDF record, RDKit-normalized)."""
import subprocess, sys, os, glob
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HUB = os.environ.get("HUB_CONVERT", "target/release/examples/hub_convert")
OB = os.environ.get("OBABEL", "obabel")
out = sys.argv[1]; fmts = sys.argv[2].split(","); srcs = sys.argv[3:]
def norm(smi):
    smi = smi.split("\t")[0].strip()
    m = Chem.MolFromSmiles(smi)
    if m is None: return "BAD:" + smi
    return Chem.MolToSmiles(m)
def run(cmd):
    try: return subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout
    except subprocess.TimeoutExpired: return ""
os.makedirs(out, exist_ok=True)
mols = []
for src in srcs:
    text = open(src).read()
    for k, rec in enumerate(text.split("$$$$\n")):
        if rec.strip():
            p = f"{out}/{os.path.basename(src)}.{k}.sdf"
            open(p, "w").write(rec + "$$$$\n"); mols.append(p)
ref = {p: norm(run([OB, "-isdf", p, "-ocan"]).splitlines()[0]) for p in mols}
for fmt in fmts:
    hub_ok = ob_ok = n = 0; diffs = []
    for p in mols:
        g = p[:-4] + "." + fmt
        subprocess.run([OB, "-isdf", p, "-o" + fmt, "-O", g], capture_output=True)
        if not os.path.exists(g): continue
        n += 1
        h = run([HUB, fmt, "can", g]); o = run([OB, "-i" + fmt, g, "-ocan"])
        hn = norm(h.splitlines()[0]) if h and not h.startswith("ERROR") else "ERR:" + h.strip()[:80]
        on = norm(o.splitlines()[0]) if o.strip() else "ERR"
        hub_ok += hn == ref[p]; ob_ok += on == ref[p]
        if hn != ref[p]: diffs.append((os.path.basename(g), ref[p][:60], hn[:60], on == ref[p]))
    print(f"{fmt}: chematic {hub_ok}/{n}, openbabel {ob_ok}/{n}")
    for d in diffs[:4]: print("   ", *d)
