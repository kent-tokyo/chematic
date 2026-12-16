import json, sys
from rdkit import Chem
from rdkit.Chem import AllChem
smis = json.load(open(sys.argv[1]))
out = []
for smi in smis:
    for tol in [1e9, 100.0, 10.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003]:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        p = AllChem.ETKDGv3(); p.randomSeed = 42
        p.useExpTorsionAnglePrefs = False; p.useBasicKnowledge = False
        p.optimizerForceTol = tol; p.trackFailures = True
        ok = AllChem.EmbedMolecule(m, p)
        out.append({"smiles": smi, "tol": tol, "fail": list(p.GetFailureCounts()),
                    "coords": None if ok != 0 else [[float(v).hex() for v in pt] for pt in m.GetConformer().GetPositions()]})
json.dump(out, open(sys.argv[2], "w"))
