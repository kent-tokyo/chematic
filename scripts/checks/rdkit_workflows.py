"""Ordinary RDKit programs, run unchanged by ``check_rdkit_workflows.py``.

Each entry is a complete program that imports from ``rdkit`` and leaves its
answer in ``result``. The checker runs it as written, then again with
``from rdkit`` replaced by ``from chematic.rdkit_compat``, and compares the two
answers. Nothing else changes between the runs.

``MOLS`` is a list of SMILES defined for every program.
"""

MOLS = [
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    "c1ccncc1",
    "CCO",
    "C[C@H](N)C(=O)O",
    "O=C(O)CCCCC(=O)O",
    "Clc1ccc(cc1)C(c1ccccc1)N1CCNCC1",
    "CS(=O)(=O)Nc1ccc(Br)cc1",
    "CC(=O)[O-].[Na+]",
    "C1CC2CCC1CC2",
    "OCC1OC(O)C(O)C(O)C1O",
]

_HEAD = "from rdkit import Chem\n"
_D = _HEAD + "from rdkit.Chem import Descriptors\n"
_R = _HEAD + "from rdkit.Chem import rdMolDescriptors\n"
_M = _HEAD + "mols = [Chem.MolFromSmiles(s) for s in MOLS]\n"
_FP = (
    "from rdkit import Chem, DataStructs\n"
    "from rdkit.Chem import AllChem\n"
    "mols = [Chem.MolFromSmiles(s) for s in MOLS]\n"
    "fps = [AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048) for m in mols]\n"
)
_GEN = (
    "from rdkit import Chem, DataStructs\n"
    "from rdkit.Chem import rdFingerprintGenerator\n"
    "mols = [Chem.MolFromSmiles(s) for s in MOLS]\n"
    "gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)\n"
)


def _each(head: str, expression: str) -> str:
    return head + f"result = [{expression} for m in (Chem.MolFromSmiles(s) for s in MOLS)]\n"


WORKFLOWS: dict[str, str] = {
    # reading and writing
    "count atoms and bonds": _M + "result = [(m.GetNumAtoms(), m.GetNumBonds()) for m in mols]",
    "heavy atom count": _M + "result = [m.GetNumHeavyAtoms() for m in mols]",
    "invalid input is None": _HEAD + "result = [Chem.MolFromSmiles(s) is None for s in ('C1CC', 'xx', 'CC')]",
    "drop unreadable rows": _HEAD + "rows = ['CCO', 'C1CC', 'c1ccccc1']\n"
    "result = [s for s in rows if Chem.MolFromSmiles(s) is not None]",
    "element histogram": _M + "out = {}\nfor m in mols:\n    for a in m.GetAtoms():\n"
    "        out[a.GetSymbol()] = out.get(a.GetSymbol(), 0) + 1\nresult = out",
    "formal charge per molecule": _M + "result = [sum(a.GetFormalCharge() for a in m.GetAtoms()) for m in mols]",
    "aromatic atom indices": _M + "result = [[a.GetIdx() for a in m.GetAtoms() if a.GetIsAromatic()] for m in mols]",
    "degree and hydrogens": _M + "result = [[(a.GetDegree(), a.GetTotalNumHs()) for a in m.GetAtoms()] for m in mols]",
    "atomic numbers": _M + "result = [[a.GetAtomicNum() for a in m.GetAtoms()] for m in mols]",
    "bond list": _M + "result = [[(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType())) for b in m.GetBonds()] for m in mols]",
    "bond orders": _M + "result = [sum(b.GetBondTypeAsDouble() for b in m.GetBonds()) for m in mols]",
    "ring sizes": _M + "result = [sorted(len(r) for r in m.GetRingInfo().AtomRings()) for m in mols]",
    "ring membership": _M + "result = [[a.IsInRing() for a in m.GetAtoms()] for m in mols]",
    "six-membered ring atoms": _M + "result = [sum(a.IsInRingSize(6) for a in m.GetAtoms()) for m in mols]",
    "ring bonds": _M + "result = [sum(b.IsInRing() for b in m.GetBonds()) for m in mols]",
    "adjacency matrix": _M + "result = [Chem.GetAdjacencyMatrix(m).tolist() for m in mols]",
    "topological distances": _M + "result = [Chem.GetDistanceMatrix(m).tolist() for m in mols]",
    "add hydrogens": _M + "result = [Chem.AddHs(m).GetNumAtoms() for m in mols]",
    "add then remove hydrogens": _M + "result = [Chem.RemoveHs(Chem.AddHs(m)).GetNumAtoms() for m in mols]",
    "renumber atoms": _HEAD + "m = Chem.MolFromSmiles('CCO')\n"
    "r = Chem.RenumberAtoms(m, [2, 1, 0])\nresult = [a.GetSymbol() for a in r.GetAtoms()]",
    "molecule block round trip": _M + "result = [Chem.MolFromMolBlock(Chem.MolToMolBlock(m)).GetNumAtoms() for m in mols]",
    "properties": _HEAD + "m = Chem.MolFromSmiles('CCO')\nm.SetProp('_Name', 'ethanol')\n"
    "m.SetIntProp('n', 3)\nresult = (m.GetProp('_Name'), m.GetIntProp('n'), m.HasProp('n'), m.HasProp('x'))",
    "edit a molecule": _HEAD + "w = Chem.RWMol(Chem.MolFromSmiles('CC'))\ni = w.AddAtom(Chem.Atom(8))\n"
    "w.AddBond(1, i, Chem.BondType.SINGLE)\nm = w.GetMol()\nChem.SanitizeMol(m)\n"
    "result = [a.GetSymbol() for a in m.GetAtoms()]",
    # substructure
    "has substructure": _M + "q = Chem.MolFromSmarts('C(=O)[OH]')\nresult = [m.HasSubstructMatch(q) for m in mols]",
    "first match": _M + "q = Chem.MolFromSmarts('c1ccccc1')\nresult = [sorted(m.GetSubstructMatch(q)) for m in mols]",
    "all matches": _M + "q = Chem.MolFromSmarts('[NX3]')\nresult = [sorted(m.GetSubstructMatches(q)) for m in mols]",
    "count hydroxyls": _M + "q = Chem.MolFromSmarts('[OX2H]')\nresult = [len(m.GetSubstructMatches(q)) for m in mols]",
    "filter a library": _M + "q = Chem.MolFromSmarts('[#7]')\nresult = [MOLS[i] for i, m in enumerate(mols) if m.HasSubstructMatch(q)]",
    "halogen filter": _M + "q = Chem.MolFromSmarts('[F,Cl,Br,I]')\nresult = sum(m.HasSubstructMatch(q) for m in mols)",
    "delete a substructure": _M + "q = Chem.MolFromSmarts('[Na+]')\n"
    "result = [Chem.DeleteSubstructs(m, q).GetNumAtoms() for m in mols]",
    # descriptors
    "molecular weight": _each(_D, "round(Descriptors.MolWt(m), 4)"),
    "exact mass": _each(_D, "round(Descriptors.ExactMolWt(m), 4)"),
    "logP": _each(_D, "round(Descriptors.MolLogP(m), 4)"),
    "TPSA": _each(_D, "round(Descriptors.TPSA(m), 4)"),
    "rule of five": _each(_D, "(Descriptors.MolWt(m) <= 500, Descriptors.MolLogP(m) <= 5, "
                          "Descriptors.NumHDonors(m) <= 5, Descriptors.NumHAcceptors(m) <= 10)"),
    "veber": _each(_D, "Descriptors.NumRotatableBonds(m) <= 10 and Descriptors.TPSA(m) <= 140"),
    "QED": _each(_HEAD + "from rdkit.Chem import QED\n", "round(QED.qed(m), 4)"),
    "Crippen": _each(_HEAD + "from rdkit.Chem import Crippen\n", "(round(Crippen.MolLogP(m), 4), round(Crippen.MolMR(m), 4))"),
    "Lipinski module": _each(_HEAD + "from rdkit.Chem import Lipinski\n", "(Lipinski.NumHDonors(m), Lipinski.HeavyAtomCount(m), Lipinski.RingCount(m))"),
    "graph indices": _each(_HEAD + "from rdkit.Chem import GraphDescriptors\n", "(round(GraphDescriptors.BertzCT(m), 4), round(GraphDescriptors.BalabanJ(m), 4))"),
    "surface area": _each(_HEAD + "from rdkit.Chem import MolSurf\n", "(round(MolSurf.LabuteASA(m), 4), round(MolSurf.PEOE_VSA1(m), 4))"),
    "fragment counts": _each(_HEAD + "from rdkit.Chem import Fragments\n", "(Fragments.fr_benzene(m), Fragments.fr_COO(m), Fragments.fr_halogen(m))"),
    "whole descriptor table": _D + "result = []\nfor s in MOLS[:4]:\n"
    "    d = Descriptors.CalcMolDescriptors(Chem.MolFromSmiles(s))\n"
    "    result.append({k: round(float(v), 4) for k, v in d.items()})",
    "descList loop": _D + "m = Chem.MolFromSmiles(MOLS[0])\n"
    "result = [(name, round(float(f(m)), 4)) for name, f in Descriptors.descList]",
    "feature matrix": _D + "names = ['MolWt', 'MolLogP', 'TPSA', 'NumHAcceptors', 'FractionCSP3']\n"
    "result = [[round(float(getattr(Descriptors, n)(Chem.MolFromSmiles(s))), 3) for n in names] for s in MOLS]",
    "rdMolDescriptors counts": _each(_R, "(rdMolDescriptors.CalcNumRings(m), rdMolDescriptors.CalcNumAromaticRings(m), "
                                    "rdMolDescriptors.CalcNumAliphaticRings(m), rdMolDescriptors.CalcNumHeterocycles(m))"),
    "formula": _each(_R, "rdMolDescriptors.CalcMolFormula(m)"),
    "shape indices": _each(_R, "(round(rdMolDescriptors.CalcKappa1(m), 4), round(rdMolDescriptors.CalcChi0v(m), 4))"),
    "Crippen pair": _each(_R, "tuple(round(v, 4) for v in rdMolDescriptors.CalcCrippenDescriptors(m))"),
    "hydrogen bonding": _each(_R, "(rdMolDescriptors.CalcNumHBA(m), rdMolDescriptors.CalcNumHBD(m), "
                             "rdMolDescriptors.CalcNumLipinskiHBA(m), rdMolDescriptors.CalcNumLipinskiHBD(m))"),
    "import AllChem path": "from rdkit import Chem\nfrom rdkit.Chem.AllChem import GetMorganFingerprintAsBitVect\n"
    "result = sorted(GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(MOLS[0]), 2).GetOnBits())",
    "import descriptor functions": _HEAD + "from rdkit.Chem.Descriptors import MolWt, TPSA\n"
    "m = Chem.MolFromSmiles(MOLS[0])\nresult = (round(MolWt(m), 4), round(TPSA(m), 4))",
    # fingerprints and similarity
    "Morgan bits": _FP + "result = [sorted(fp.GetOnBits()) for fp in fps]",
    "Morgan on-bit count": _FP + "result = [fp.GetNumOnBits() for fp in fps]",
    "similarity to a query": _FP + "result = [round(DataStructs.TanimotoSimilarity(fps[0], f), 6) for f in fps]",
    "bulk similarity": _FP + "result = [round(v, 6) for v in DataStructs.BulkTanimotoSimilarity(fps[0], fps)]",
    "Dice similarity": _FP + "result = [round(DataStructs.DiceSimilarity(fps[0], f), 6) for f in fps]",
    "nearest neighbours": _FP + "scores = DataStructs.BulkTanimotoSimilarity(fps[0], fps)\n"
    "result = sorted(range(len(fps)), key=lambda i: (-scores[i], i))[:3]",
    "bit info": _HEAD + "from rdkit.Chem import AllChem\ninfo = {}\n"
    "AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(MOLS[0]), 2, bitInfo=info)\n"
    "result = {k: sorted(v) for k, v in info.items()}",
    "generator fingerprints": _GEN + "result = [sorted(gen.GetFingerprint(m).GetOnBits()) for m in mols]",
    "numpy conversion": _FP + "import numpy as np\narr = np.zeros((0,), dtype=np.int8)\n"
    "DataStructs.ConvertToNumpyArray(fps[0], arr)\nresult = (int(arr.sum()), arr.shape)",
    # files
    "write and read SDF": _HEAD + "import os, tempfile\npath = os.path.join(tempfile.mkdtemp(), 'x.sdf')\n"
    "w = Chem.SDWriter(path)\nfor s in MOLS[:5]:\n    m = Chem.MolFromSmiles(s)\n    m.SetProp('_Name', s)\n"
    "    w.write(m)\nw.close()\nresult = [(m.GetProp('_Name'), m.GetNumAtoms()) for m in Chem.SDMolSupplier(path)]",
    "read a SMILES file": _HEAD + "import os, tempfile\npath = os.path.join(tempfile.mkdtemp(), 'x.smi')\n"
    "open(path, 'w').write('smiles name\\nCCO a\\nc1ccccc1 b\\n')\n"
    "result = [(m.GetProp('_Name'), m.GetNumAtoms()) for m in Chem.SmilesMolSupplier(path)]",
    # atoms and bonds as RDKit perceives them
    "hybridization": _M + "result = [[str(a.GetHybridization()) for a in m.GetAtoms()] for m in mols]",
    "chiral tags": _M + "result = [[str(a.GetChiralTag()) for a in m.GetAtoms()] for m in mols]",
    "hydrogens and valence": _M + "result = [[(a.GetNumExplicitHs(), a.GetNumImplicitHs(), a.GetTotalValence()) for a in m.GetAtoms()] for m in mols]",
    "neighbour symbols": _M + "result = [[sorted(n.GetSymbol() for n in a.GetNeighbors()) for a in m.GetAtoms()] for m in mols]",
    "conjugated bonds": _M + "result = [[b.GetIsConjugated() for b in (m.GetBondBetweenAtoms(x.GetBeginAtomIdx(), x.GetEndAtomIdx()) for x in m.GetBonds())] for m in mols]",
    "double bond stereo": _HEAD + "result = [sorted(str(b.GetStereo()) for b in Chem.MolFromSmiles(s).GetBonds())"
    " for s in ('C/C=C/C', 'C/C=C\\C', 'CC=CC')]",
    # other fingerprints
    "RDK fingerprint": _M + "result = [sorted(Chem.RDKFingerprint(m).GetOnBits()) for m in mols]",
    "pattern fingerprint": _M + "result = [sorted(Chem.PatternFingerprint(m).GetOnBits()) for m in mols]",
    "MACCS keys": "from rdkit import Chem\nfrom rdkit.Chem import MACCSkeys\n"
    "result = [sorted(MACCSkeys.GenMACCSKeys(Chem.MolFromSmiles(s)).GetOnBits()) for s in MOLS]",
    "atom pair and torsion generators": _GEN + "result = [[sorted(g(fpSize=2048).GetFingerprint(m).GetOnBits()) for m in mols]"
    " for g in (rdFingerprintGenerator.GetAtomPairGenerator, rdFingerprintGenerator.GetTopologicalTorsionGenerator)]",
    "generator numpy": _GEN + "result = [gen.GetFingerprintAsNumPy(m).nonzero()[0].tolist() for m in mols]",
    "other similarities": _FP + "result = [[round(f(fps[0], x), 6) for x in fps] for f in (DataStructs.CosineSimilarity, DataStructs.SokalSimilarity,"
    " DataStructs.KulczynskiSimilarity, DataStructs.McConnaugheySimilarity, DataStructs.RusselSimilarity)]",
    "Tversky similarity": _FP + "result = [round(DataStructs.TverskySimilarity(fps[0], x, 0.2, 0.8), 6) for x in fps]",
}
