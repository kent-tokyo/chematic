#!/usr/bin/env python3
"""Per-record comparison for multi-record files: every record's can SMILES."""
import subprocess, sys, os
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HUB = os.environ.get("HUB_CONVERT", "target/release/examples/hub_convert")
OB = os.environ.get("OBABEL", "obabel")
def norm(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        m = Chem.MolFromSmiles(smi, sanitize=False)
        if m is None: return "UNPARSEABLE:" + smi
    return Chem.MolToSmiles(m)
def run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=120).stdout
    except subprocess.TimeoutExpired:
        return "ERROR: timeout"
tot = same = 0
for line in sys.stdin:
    fmt, path = line.split()
    hub = run([HUB, fmt, "can", path])
    ob = run([OB, f"-i{fmt}", path, "-ocan"])
    if hub.startswith("ERROR"):
        print("HUBERR", os.path.basename(path), hub.strip()[:150]); continue
    h = [l.split("\t")[0] for l in hub.splitlines() if l.strip()]
    o = [l.split("\t")[0] for l in ob.splitlines() if l.strip()]
    if len(h) != len(o):
        print("COUNT", os.path.basename(path), len(h), len(o)); 
    for k,(a,b) in enumerate(zip(h,o)):
        tot += 1
        na, nb = norm(a), norm(b)
        if na == nb: same += 1
        else: print("DIFF", os.path.basename(path), k, "|", na[:100], "|", nb[:100])
print(f"{same}/{tot} records identical")
