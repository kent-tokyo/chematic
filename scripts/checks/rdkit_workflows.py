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
    # argument options, standardization, fragmentation, MCS and reactions
    'hydrogens including neighbours': _each(_HEAD, '[a.GetTotalNumHs(includeNeighbors=True) for a in m.GetAtoms()]'),
    'implicit and explicit valence': _each(_HEAD, '[(a.GetImplicitValence(), a.GetExplicitValence()) for a in m.GetAtoms()]'),
    'atom masses': _each(_HEAD, '[round(a.GetMass(), 4) for a in m.GetAtoms()]'),
    'atom owning molecule': _each(_HEAD, '[a.GetOwningMol().GetNumAtoms() for a in m.GetAtoms()]'),
    'other end of each bond': _each(_HEAD, '[b.GetOtherAtomIdx(b.GetBeginAtomIdx()) for b in m.GetBonds()]'),
    'bond valence contribution': _each(_HEAD, '[[b.GetValenceContrib(a) for a in (b.GetBeginAtom(), b.GetEndAtom())] for b in m.GetBonds()]'),
    'bonds in six-membered rings': _each(_HEAD, '[b.IsInRingSize(6) for b in m.GetBonds()]'),
    'ring sizes per atom': _each(_HEAD, '[sorted(m.GetRingInfo().AtomRingSizes(a.GetIdx())) for a in m.GetAtoms()]'),
    'smallest ring per bond': _each(_HEAD, '[m.GetRingInfo().MinBondRingSize(b.GetIdx()) for b in m.GetBonds()]'),
    'atoms sharing a ring': _each(_HEAD, '[m.GetRingInfo().AreAtomsInSameRing(0, a.GetIdx()) for a in m.GetAtoms()]'),
    'heavy atoms and bonds': _each(_HEAD, '(m.GetNumAtoms(onlyHeavy=True), m.GetNumBonds(onlyHeavy=True))'),
    'atoms with hydrogens counted': _each(_HEAD, 'm.GetNumAtoms(onlyExplicit=False)'),
    'aromatic atoms by iterator': _each(_HEAD, '[a.GetIdx() for a in m.GetAromaticAtoms()]'),
    'atom properties': _M + "result = []\nfor m in mols:\n    a = m.GetAtomWithIdx(0)\n    a.SetIntProp('rank', 7)\n    result.append((a.GetIntProp('rank'), a.HasProp('rank'), a.HasProp('x')))",
    'bond properties': _M + "result = []\nfor m in mols:\n    if m.GetNumBonds():\n        b = m.GetBondWithIdx(0)\n        b.SetProp('tag', 'first')\n        result.append(b.GetProp('tag'))",
    'SMILES replacements': _HEAD + "m = Chem.MolFromSmiles('OC{Ph}', replacements={'{Ph}': 'c1ccccc1'})\nresult = (m.GetNumAtoms(), m.GetNumBonds())",
    'SMILES without stereo': _each(_HEAD, 'Chem.MolToSmiles(m, isomericSmiles=False)'),
    'Kekule SMILES': _each(_HEAD, 'Chem.MolToSmiles(m, kekuleSmiles=True)'),
    'SMILES with every bond': _each(_HEAD, 'Chem.MolToSmiles(m, allBondsExplicit=True)'),
    'SMILES with every hydrogen': _each(_HEAD, 'Chem.MolToSmiles(m, allHsExplicit=True)'),
    'SMILES rooted at an atom': _each(_HEAD, 'Chem.MolToSmiles(m, rootedAtAtom=1)'),
    'canonical SMILES without chirality': _HEAD + "result = [Chem.CanonSmiles(s, useChiral=0) for s in ('C[C@H](N)C(=O)O', 'C/C=C/C')]",
    'non-unique matches': _M + "q = Chem.MolFromSmarts('C~C')\nresult = [len(m.GetSubstructMatches(q, uniquify=False)) for m in mols]",
    'heavy-atom weights': _each(_HEAD, "(round(__import__('math').fsum([a.GetMass() for a in m.GetAtoms()]), 3))"),
    'exact and average weight of heavy atoms': _D + "result = [(round(Descriptors.MolWt(m, onlyHeavy=True), 3), round(Descriptors.ExactMolWt(m, onlyHeavy=True), 4)) for m in (Chem.MolFromSmiles(s) for s in MOLS)]",
    'distances instead of similarities': _FP + 'result = [round(DataStructs.TanimotoSimilarity(fps[0], x, returnDistance=True), 6) for x in fps]',
    'bulk distances': _FP + 'result = [round(v, 6) for v in DataStructs.BulkDiceSimilarity(fps[0], fps, returnDistance=True)]',
    'asymmetric similarity': _FP + 'result = [round(DataStructs.AsymmetricSimilarity(fps[0], x), 6) for x in fps]',
    'Braun-Blanquet similarity': _FP + 'result = [round(v, 6) for v in DataStructs.BulkBraunBlanquetSimilarity(fps[0], fps)]',
    'on-bit similarity': _FP + 'result = [round(DataStructs.OnBitSimilarity(fps[0], x), 6) for x in fps]',
    'all-bit similarity': _FP + 'result = [round(DataStructs.AllBitSimilarity(fps[0], x), 6) for x in fps]',
    'Rogot-Goldberg similarity': _FP + 'result = [round(v, 6) for v in DataStructs.BulkRogotGoldbergSimilarity(fps[0], fps)]',
    'bit vector to text': _FP + 'result = [DataStructs.BitVectToText(f)[:64] for f in fps]',
    'combined bit vectors': _FP + 'result = [((fps[0] & x).GetNumOnBits(), (fps[0] | x).GetNumOnBits(), (fps[0] ^ x).GetNumOnBits()) for x in fps]',
    'bit vector from a string': 'from rdkit import DataStructs\nfp = DataStructs.CreateFromBitString("10110")\nresult = list(fp.GetOnBits())',
    'set and unset bits': 'from rdkit import DataStructs\nfp = DataStructs.ExplicitBitVect(64)\nfp.SetBitsFromList([1, 5, 9])\nfp.UnSetBit(5)\nresult = list(fp.GetOnBits())',
    'count fingerprints': _GEN + 'result = [sorted(gen.GetCountFingerprint(m).GetNonzeroElements().items()) for m in mols]',
    'sparse count fingerprints': _GEN + 'result = [sorted(gen.GetSparseCountFingerprint(m).GetNonzeroElements().items()) for m in mols]',
    'count fingerprint arrays': _GEN + 'result = [gen.GetCountFingerprintAsNumPy(m).nonzero()[0].tolist() for m in mols]',
    'count similarity': _GEN + 'result = [round(DataStructs.TanimotoSimilarity(gen.GetCountFingerprint(mols[0]), gen.GetCountFingerprint(m)), 6) for m in mols]',
    'InChI': _each(_HEAD, 'Chem.MolToInchi(m)'),
    'InChIKey': _each(_HEAD, 'Chem.MolToInchiKey(m)'),
    'InChI round trip': _M + "result = [Chem.MolToSmiles(Chem.MolFromInchi(Chem.MolToInchi(m)), isomericSmiles=False) for m in mols]",
    'inchi module': _HEAD + "from rdkit.Chem import inchi\nresult = [inchi.MolToInchiKey(Chem.MolFromSmiles(s)) for s in MOLS]",
    'Murcko scaffold SMILES': _HEAD + 'from rdkit.Chem.Scaffolds import MurckoScaffold\n' + 'result = [MurckoScaffold.MurckoScaffoldSmiles(s) for s in MOLS]',
    'Murcko scaffold with chirality': _HEAD + 'from rdkit.Chem.Scaffolds import MurckoScaffold\n' + 'result = [MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(s), includeChirality=True) for s in MOLS]',
    'Murcko scaffold size': _HEAD + 'from rdkit.Chem.Scaffolds import MurckoScaffold\n' + 'result = [MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(s)).GetNumAtoms() for s in MOLS]',
    'group by scaffold': _HEAD + 'from rdkit.Chem.Scaffolds import MurckoScaffold\n' + 'groups = {}\nfor s in MOLS:\n    groups.setdefault(MurckoScaffold.MurckoScaffoldSmiles(s), []).append(s)\nresult = groups',
    'standardize: cleanup': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.Cleanup(m), kekuleSmiles=True) for m in mols]',
    'standardize: largest fragment': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.LargestFragmentChooser().choose(m), kekuleSmiles=True) for m in mols]',
    'standardize: uncharge': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(m), kekuleSmiles=True) for m in mols]',
    'standardize: fragment parent': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.FragmentParent(m), kekuleSmiles=True) for m in mols]',
    'standardize: charge parent': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.ChargeParent(m), kekuleSmiles=True) for m in mols]',
    'standardize: normalize': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.Normalizer().normalize(m), kekuleSmiles=True) for m in mols]',
    'standardize: reionize': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.Reionizer().reionize(m), kekuleSmiles=True) for m in mols]',
    'standardize: canonical tautomer': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.TautomerEnumerator().Canonicalize(m), kekuleSmiles=True) for m in mols]',
    'standardize: desalt then uncharge': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'result = [Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(rdMolStandardize.LargestFragmentChooser().choose(m)), kekuleSmiles=True) for m in mols]',
    'standardize: charges after uncharging': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nsalted = MOLS + ["CC(=O)[O-].[Na+]", "C[NH+](C)CC(=O)[O-]", "Cl.NCCc1ccccc1"]\nmols = [Chem.MolFromSmiles(s) for s in salted]\n' + 'u = rdMolStandardize.Uncharger()\nresult = [[a.GetFormalCharge() for a in u.uncharge(m).GetAtoms()] for m in mols]',
    'BRICS fragments': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(BRICS.BRICSDecompose(Chem.MolFromSmiles(s))) for s in MOLS]',
    'BRICS bonds': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [list(BRICS.FindBRICSBonds(Chem.MolFromSmiles(s))) for s in MOLS]',
    'BRICS bond breaking': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [Chem.MolToSmiles(BRICS.BreakBRICSBonds(Chem.MolFromSmiles(s)), kekuleSmiles=True) for s in MOLS]',
    'BRICS non-leaf fragments': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(BRICS.BRICSDecompose(Chem.MolFromSmiles(s), keepNonLeafNodes=True)) for s in MOLS]',
    'BRICS single pass': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(BRICS.BRICSDecompose(Chem.MolFromSmiles(s), singlePass=True)) for s in MOLS]',
    'BRICS minimum size': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(BRICS.BRICSDecompose(Chem.MolFromSmiles(s), minFragmentSize=3)) for s in MOLS]',
    'BRICS fragment molecules': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(f.GetNumAtoms() for f in BRICS.BRICSDecompose(Chem.MolFromSmiles(s), returnMols=True)) for s in MOLS]',
    'RECAP leaves': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(Recap.RecapDecompose(Chem.MolFromSmiles(s)).GetLeaves()) for s in MOLS]',
    'RECAP children': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(Recap.RecapDecompose(Chem.MolFromSmiles(s)).children) for s in MOLS]',
    'RECAP all fragments': _HEAD + 'from rdkit.Chem import BRICS, Recap\n' + 'result = [sorted(Recap.RecapDecompose(Chem.MolFromSmiles(s)).GetAllChildren()) for s in MOLS]',
    'MCS size': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds, r.canceled) for r in map(rdFMCS.FindMCS, mols)]',
    'MCS complete rings': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, completeRingsOnly=True) for m in mols)]',
    'MCS ring matches ring': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, ringMatchesRingOnly=True) for m in mols)]',
    'MCS match valences': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, matchValences=True) for m in mols)]',
    'MCS seeded': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + "result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, seedSmarts='cc') for m in mols)]",
    'MCS strict ring fusion': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, ringCompare=rdFMCS.RingCompare.StrictRingFusion) for m in mols)]',
    'MCS threshold': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [(r.numAtoms, r.numBonds) for r in (rdFMCS.FindMCS(m, threshold=0.5) for m in mols)]',
    'MCS as a query': _HEAD + 'from rdkit.Chem import rdFMCS\npairs = [("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"), ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "CC(C(=O)O)c1ccccc1"), ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1c(=O)c2[nH]cnc2n(C)c1=O")]\nmols = [[Chem.MolFromSmiles(s) for s in p] for p in pairs]\n' + 'result = [[x.HasSubstructMatch(r.queryMol) for x in m] for m, r in ((m, rdFMCS.FindMCS(m)) for m in mols)]',
    'reaction: amide from acid': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[C:1](=[O:2])[OH]>>[C:1](=[O:2])NC')\nresult = []\nfor group in [('CC(=O)O',), ('O=C(O)CCC(=O)O',), ('CCO',)]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: acetylation': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[NX3;H2,H1;!$(NC=O):1]>>[N:1]C(C)=O')\nresult = []\nfor group in [('NCCc1ccccc1',), ('C[C@H](N)C(=O)O',)]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: ester hydrolysis': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[C:1](=[O:2])O[C:3]>>[C:1](=[O:2])O.[C:3]O')\nresult = []\nfor group in [('CC(=O)Oc1ccccc1C(=O)O',), ('CCOC(=O)[C@@H](C)O',)]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: Suzuki coupling': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[c:1][Cl,Br,I].[c:2]B(O)O>>[c:1][c:2]')\nresult = []\nfor group in [('Clc1ccncc1', 'OB(O)c1ccccc1')]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: amide coupling': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[C:1](=O)[OH].[N!H0:2]>>[C:1](=O)[N:2]')\nresult = []\nfor group in [('CC(=O)O', 'NCC'), ('OC(=O)c1ccccc1', 'C1CCNCC1')]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: chlorination': _HEAD + 'from rdkit.Chem import AllChem\n' + "rxn = AllChem.ReactionFromSmarts('[CH2:1][OH]>>[CH2:1]Cl')\nresult = []\nfor group in [('OCCO',), ('OCc1ccccc1',)]:\n    products = rxn.RunReactants(tuple(Chem.MolFromSmiles(s) for s in group))\n    out = set()\n    for product_set in products:\n        for p in product_set:\n            Chem.SanitizeMol(p)\n        out.add(tuple(Chem.MolToSmiles(p, kekuleSmiles=True) for p in product_set))\n    result.append(sorted(out))",
    'reaction: reactant count': _HEAD + "from rdkit.Chem import AllChem\nresult = AllChem.ReactionFromSmarts('[C:1].[N:2]>>[C:1][N:2]').GetNumReactantTemplates()",
    'silence the log': _HEAD + "from rdkit import RDLogger\nRDLogger.DisableLog('rdApp.*')\nresult = Chem.MolFromSmiles('C1CC') is None",
    'AllChem has the Chem functions': 'from rdkit.Chem import AllChem\nm = AllChem.MolFromSmiles("CCO")\nresult = (AllChem.AddHs(m).GetNumAtoms(), AllChem.MolToInchiKey(m))',
    'standardize: SMILES to SMILES': _HEAD + 'from rdkit.Chem.MolStandardize import rdMolStandardize\nresult = [rdMolStandardize.StandardizeSmiles(s) for s in MOLS]',
    # fragments, salts, rings, ranks, stereo and element data
    "fragment atom indices": _HEAD + "result = [Chem.GetMolFrags(Chem.MolFromSmiles(s)) for s in MOLS]",
    "fragment molecules": _HEAD + "m = Chem.MolFromSmiles('C[C@H](N)O.[Na+].CC(=O)[O-]')\n"
    "result = [Chem.MolToSmiles(f) for f in Chem.GetMolFrags(m, asMols=True)]",
    "strip salts": "from rdkit import Chem\nfrom rdkit.Chem.SaltRemover import SaltRemover\n"
    "remover = SaltRemover()\nresult = [Chem.MolToSmiles(remover.StripMol(Chem.MolFromSmiles(s + '.Cl'))) for s in MOLS]",
    "ring sets": _M + "result = [sorted(sorted(r) for r in Chem.GetSymmSSSR(m)) for m in mols]",
    "canonical ranks": _M + "result = [list(Chem.CanonicalRankAtoms(m)) for m in mols]",
    "symmetry classes": _M + "result = [list(Chem.CanonicalRankAtoms(m, breakTies=False)) for m in mols]",
    "chiral centres": _M + "result = [Chem.FindMolChiralCenters(m, includeUnassigned=True) for m in mols]",
    "remove stereochemistry": _M + "for m in mols:\n    Chem.RemoveStereochemistry(m)\n"
    "result = [Chem.MolToSmiles(m) for m in mols]",
    "fragment smiles": _M + "result = [Chem.MolFragmentToSmiles(m, [0, 1, 2]) for m in mols if m.GetNumAtoms() > 2]",
    "formal charge": _M + "result = [Chem.GetFormalCharge(m) for m in mols]",
    "pdb block": _M + "result = [Chem.MolToPDBBlock(m) for m in mols]",
    "element data": _HEAD + "t = Chem.GetPeriodicTable()\n"
    "result = [(t.GetAtomicNumber(s), t.GetAtomicWeight(s), t.GetNOuterElecs(s), t.GetRcovalent(s))\n"
    "          for s in ('C', 'N', 'O', 'S', 'Cl', 'Br')]",
    "rdchem import path": "from rdkit import Chem\nfrom rdkit.Chem import rdchem, rdmolops, rdmolfiles\n"
    "result = [rdmolfiles.MolToSmiles(rdmolfiles.MolFromSmiles(s)) for s in MOLS]\n"
    "result += [rdchem.GetPeriodicTable().GetElementSymbol(8), rdmolops.GetFormalCharge(Chem.MolFromSmiles('[NH4+]'))]",
    "enumerate stereoisomers": "from rdkit import Chem\n"
    "from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions\n"
    "opts = StereoEnumerationOptions(maxIsomers=16)\n"
    "result = sorted(Chem.MolToSmiles(i) for i in EnumerateStereoisomers(Chem.MolFromSmiles('CC(O)C(N)C=CC'), options=opts))",
    "embed and optimise": _HEAD + "from rdkit.Chem import AllChem\n"
    "out = []\nfor s in MOLS[:8]:\n    m = Chem.AddHs(Chem.MolFromSmiles(s))\n"
    "    cid = AllChem.EmbedMolecule(m, randomSeed=42)\n"
    "    st = AllChem.MMFFOptimizeMolecule(m)\n"
    "    out.append((cid, st, [round(float(v), 2) for v in m.GetConformer().GetPositions().ravel()]))\nresult = out",
    "multiple conformers": _HEAD + "from rdkit.Chem import AllChem\n"
    "m = Chem.AddHs(Chem.MolFromSmiles('CCCCCCO'))\np = AllChem.ETKDGv3()\np.randomSeed = 5\n"
    "ids = AllChem.EmbedMultipleConfs(m, 3, p)\n"
    "res = AllChem.MMFFOptimizeMoleculeConfs(m)\n"
    "result = [list(ids), [(s, round(e, 3)) for s, e in res]]",
    "2d coordinates": _HEAD + "from rdkit.Chem import rdDepictor\n"
    "out = []\nfor s in MOLS:\n    m = Chem.MolFromSmiles(s)\n    rdDepictor.Compute2DCoords(m)\n"
    "    out.append([round(float(v), 3) for v in m.GetConformer().GetPositions().ravel()])\nresult = out",
    "gasteiger charges": _HEAD + "from rdkit.Chem import AllChem\n"
    "out = []\nfor s in MOLS:\n    for m in (Chem.MolFromSmiles(s), Chem.AddHs(Chem.MolFromSmiles(s))):\n"
    "        AllChem.ComputeGasteigerCharges(m)\n"
    "        out.append([round(a.GetDoubleProp('_GasteigerCharge'), 6) for a in m.GetAtoms()])\nresult = out",
    "butina": _FP + "from rdkit.ML.Cluster import Butina\n"
    "d = []\nfor i in range(1, len(fps)):\n"
    "    d += [1 - x for x in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])]\n"
    "result = [list(c) for c in Butina.ClusterData(d, len(fps), 0.6, isDistData=True)]",
    "UFF optimisation": _HEAD + "from rdkit.Chem import AllChem\n"
    "m = Chem.AddHs(Chem.MolFromSmiles('OCC1CCNCC1'))\n"
    "AllChem.EmbedMultipleConfs(m, 3, randomSeed=42)\n"
    "one = AllChem.UFFOptimizeMolecule(m, maxIters=500)\n"
    "res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=500)\n"
    "result = [AllChem.UFFHasAllMoleculeParams(m), one, res, m.GetConformer().GetPositions().tolist()]",
    "align conformers": _HEAD + "from rdkit.Chem import AllChem\n"
    "m = Chem.AddHs(Chem.MolFromSmiles('OCCCc1ccccc1'))\n"
    "AllChem.EmbedMultipleConfs(m, 4, randomSeed=42)\nm = Chem.RemoveHs(m)\n"
    "rms = []\nAllChem.AlignMolConformers(m, RMSlist=rms)\n"
    "result = [rms, list(AllChem.GetAllConformerBestRMS(m)), AllChem.GetConformerRMSMatrix(m),\n"
    "          m.GetConformer(3).GetPositions().tolist()]",
    "align a fragment and its parent": _HEAD + "from rdkit.Chem import AllChem, rdMolAlign\n"
    "a, b = (Chem.AddHs(Chem.MolFromSmiles(s)) for s in ('CC(=O)Nc1ccccc1', 'CC(=O)Nc1ccc(O)cc1'))\n"
    "for m in (a, b):\n    AllChem.EmbedMolecule(m, randomSeed=42)\n"
    "a, b = Chem.RemoveHs(a), Chem.RemoveHs(b)\n"
    "first = rdMolAlign.AlignMol(a, b)\npose = a.GetConformer().GetPositions().tolist()\n"
    "mapped = rdMolAlign.AlignMol(a, b, atomMap=[(0, 0), (1, 1), (2, 2), (3, 3)], weights=[1.0, 2.0, 1.0, 1.0])\n"
    "result = [first, pose, mapped, rdMolAlign.CalcRMS(a, b), rdMolAlign.GetBestRMS(a, b),\n"
    "          a.GetConformer().GetPositions().tolist()]",
    "align by shape": _HEAD + "from rdkit.Chem import AllChem, rdShapeAlign\n"
    "a, b = (Chem.AddHs(Chem.MolFromSmiles(s)) for s in ('OC(=O)c1ccccc1', 'NC(=O)c1ccncc1'))\n"
    "for m in (a, b):\n    AllChem.EmbedMolecule(m, randomSeed=42)\n"
    "result = [rdShapeAlign.AlignMol(a, b), b.GetConformer().GetPositions().tolist()]",
    "conformer editing": "from rdkit import Chem\nfrom rdkit.Geometry import Point3D\n"
    "m = Chem.MolFromSmiles('CCO')\nc = Chem.Conformer(3)\n"
    "for i in range(3):\n    c.SetAtomPosition(i, Point3D(i, 0.5 * i, 0))\n"
    "m.AddConformer(c, assignId=True)\n"
    "p = m.GetConformer().GetAtomPosition(2)\n"
    "result = [m.GetNumConformers(), p.x, p.y, p.z]",
}
