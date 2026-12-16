import json, sys
from rdkit import Chem
from rdkit.Chem import AllChem
rows = json.load(open(sys.argv[1]))
out = []
for idx, smi in rows:
    rec = {"index": idx, "smiles": smi}
    for name, exp, bk in [("dg", False, False), ("kdg", False, True), ("etdg", True, False)]:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        p = AllChem.ETKDGv3(); p.randomSeed = 42
        p.useExpTorsionAnglePrefs = exp; p.useBasicKnowledge = bk
        p.trackFailures = True
        ok = AllChem.EmbedMolecule(m, p)
        rec[name + "_fail"] = list(p.GetFailureCounts())
        if ok != 0:
            rec[name] = None; continue
        rec[name] = [[float(v).hex() for v in pt] for pt in m.GetConformer().GetPositions()]
    out.append(rec)
json.dump(out, open(sys.argv[2], "w"))
