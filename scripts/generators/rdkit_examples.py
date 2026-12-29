"""Paired RDKit / chematic examples, run by ``run_rdkit_examples.py``.

Each example is ``(category, title, rdkit_code, chematic_code, expect, note)``.
The last line of each snippet is the value that is compared.

* ``same``        the two values are equal (floats to 3 decimals).
* ``structure``   both are SMILES (or a list of them) for the same structures,
  possibly spelled differently.
* ``differs``     the values are not equal; ``note`` says why. The runner fails
  if they become equal, so that a note cannot go stale.
"""

PREAMBLE_RDKIT = """
import io
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Crippen, Descriptors, QED, inchi, rdFMCS, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
M = Chem.MolFromSmiles
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
ALANINE = "C[C@@H](C(=O)O)N"
BUTENE = "C/C=C/C"
SALT = "CC(=O)[O-].[Na+]"
LIBRARY = ["CCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O", "c1ccncc1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"]
morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def bits(fp):
    return sorted(fp.GetOnBits())
"""

PREAMBLE_CHEMATIC = """
import io
import numpy as np
import chematic
M = chematic.from_smiles
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
ALANINE = "C[C@@H](C(=O)O)N"
BUTENE = "C/C=C/C"
SALT = "CC(=O)[O-].[Na+]"
LIBRARY = ["CCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O", "c1ccncc1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"]
def bits(packed):
    return np.flatnonzero(np.unpackbits(np.frombuffer(bytes(packed), np.uint8), bitorder="little")).tolist()
def on(array):
    return np.flatnonzero(array).tolist()
"""


def both(category, title, rdkit, chematic, note=""):
    return (category, title, rdkit, chematic, "same", note)


def structure(category, title, rdkit, chematic, note=""):
    return (category, title, rdkit, chematic, "structure", note)


def differs(category, title, rdkit, chematic, note):
    return (category, title, rdkit, chematic, "differs", note)


def descriptor(title, rdkit, chematic, smiles="ASPIRIN"):
    return both("Descriptors", title, f"m = M({smiles})\n{rdkit}", f"m = M({smiles})\n{chematic}")


EXAMPLES = [
    # --- reading and writing molecules -------------------------------------
    structure("Molecules", "Parse SMILES and write it back", "Chem.MolToSmiles(M(ASPIRIN))", "M(ASPIRIN).smiles"),
    structure("Molecules", "Write SMILES as RDKit spells it", "Chem.MolToSmiles(M(CAFFEINE))", "chematic.from_smiles_rdkit(CAFFEINE).rdkit_smiles"),
    both("Molecules", "Exactly the RDKit canonical string", "Chem.MolToSmiles(M(ASPIRIN))", "chematic.from_smiles_rdkit(ASPIRIN).rdkit_smiles"),
    both("Molecules", "Exact RDKit string with stereo", "Chem.MolToSmiles(M(ALANINE))", "chematic.from_smiles_rdkit(ALANINE).rdkit_smiles"),
    structure("Molecules", "Kekulé input", 'Chem.MolToSmiles(M("C1=CC=CC=C1"))', 'chematic.from_smiles_rdkit("C1=CC=CC=C1").smiles'),
    differs("Molecules", "Invalid SMILES", 'Chem.MolFromSmiles("C1CC")', 'try:\n    chematic.from_smiles("C1CC")\nexcept Exception as e:\n    r = type(e).__name__\nr', "RDKit returns None; chematic raises a typed error."),
    both("Molecules", "Test whether SMILES parses", 'Chem.MolFromSmiles("C1CC") is not None', 'chematic.is_valid_smiles("C1CC")'),
    both("Molecules", "Heavy atom count", "M(ASPIRIN).GetNumAtoms()", "M(ASPIRIN).heavy_atoms"),
    both("Molecules", "Atom count with hydrogens", "Chem.AddHs(M(ASPIRIN)).GetNumAtoms()", "M(ASPIRIN).add_hydrogens().atom_count"),
    both("Molecules", "Molecular formula", "rdMolDescriptors.CalcMolFormula(M(CAFFEINE))", "M(CAFFEINE).formula"),
    structure("Molecules", "Remove explicit hydrogens", 'Chem.MolToSmiles(Chem.RemoveHs(Chem.AddHs(M("CCO"))))', 'M("CCO").add_hydrogens().remove_hydrogens().smiles'),
    structure("Molecules", "Renumber atoms", 'Chem.MolToSmiles(Chem.RenumberAtoms(M("CCO"), [2, 1, 0]))', 'M("CCO").renumber_atoms([2, 1, 0]).smiles'),
    structure("Molecules", "Randomised SMILES", "[Chem.MolToSmiles(M(Chem.MolToRandomSmilesVect(M(ASPIRIN), 1, randomSeed=1)[0]))]", "[M(M(ASPIRIN).random_smiles(1)).smiles]", "The random strings differ; both describe the input."),

    # --- files --------------------------------------------------------------
    structure("Files", "MOL block round trip within one library", "Chem.MolToSmiles(Chem.MolFromMolBlock(Chem.MolToMolBlock(M(ASPIRIN))))", "chematic.from_mol_block(M(ASPIRIN).to_mol_block()).smiles"),
    structure("Files", "Read a MOL block written by RDKit", "Chem.MolToSmiles(M(ALANINE))", "from rdkit import Chem\nfrom rdkit.Chem import AllChem\nm = Chem.MolFromSmiles(ALANINE)\nAllChem.Compute2DCoords(m)\nchematic.from_mol_block(Chem.MolToMolBlock(m)).smiles"),
    structure("Files", "RDKit reads a MOL block written by chematic", "Chem.MolToSmiles(M(ALANINE))", "from rdkit import Chem\nChem.MolToSmiles(Chem.MolFromMolBlock(M(ALANINE).to_mol_block()))"),
    structure("Files", "V3000 MOL block", "Chem.MolToSmiles(Chem.MolFromMolBlock(Chem.MolToMolBlock(M(CAFFEINE), forceV3000=True)))", "chematic.from_mol_v3000(M(CAFFEINE).to_mol_v3000([])).smiles"),
    both("Files", "Read an SDF with data fields", 'm = M("CCO")\nm.SetProp("_Name", "ethanol")\nm.SetProp("id", "7")\nbuf = io.StringIO()\nw = Chem.SDWriter(buf)\nw.write(m)\nw.close()\ns = Chem.SDMolSupplier()\ns.SetData(buf.getvalue())\n[(x.GetProp("_Name"), x.GetProp("id"), x.GetNumAtoms()) for x in s]',
         'import tempfile, pathlib\nfrom chematic import rdkit_compat as C\np = pathlib.Path(tempfile.mkdtemp()) / "a.sdf"\nm = C.MolFromSmiles("CCO")\nm.SetName("ethanol")\nm.SetProp("id", "7")\nw = C.SDWriter(str(p))\nw.write(m)\nw.close()\n[(x.GetName(), x.GetProp("id"), x.GetNumAtoms()) for x in C.SDMolSupplier(str(p))]'),
    structure("Files", "Stream an SDF file", '[Chem.MolToSmiles(M(s)) for s in LIBRARY]',
              'import tempfile, pathlib\np = pathlib.Path(tempfile.mkdtemp()) / "a.sdf"\np.write_text("".join(M(s).to_mol_block().rstrip() + "\\n$$$$\\n" for s in LIBRARY))\n[r.smiles if hasattr(r, "smiles") else r[0].smiles for r in chematic.iter_sdf(str(p))]'),
    structure("Files", "Read a SMILES file", '[Chem.MolToSmiles(M(s)) for s in ["CCO", "CCN"]]', '[m.smiles for m, name in chematic.parse_smi_file("CCO a\\nCCN b\\n")]'),
    structure("Files", "Read InChI", 'Chem.MolToSmiles(Chem.MolFromInchi("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"))', 'chematic.from_inchi("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3").smiles'),

    # --- identifiers --------------------------------------------------------
    both("Identifiers", "Standard InChI", "inchi.MolToInchi(M(ASPIRIN))", "M(ASPIRIN).standard_inchi"),
    both("Identifiers", "Standard InChIKey", "inchi.MolToInchiKey(M(ASPIRIN))", "M(ASPIRIN).standard_inchikey"),
    both("Identifiers", "InChIKey with tetrahedral stereo", "inchi.MolToInchiKey(M(ALANINE))", "M(ALANINE).standard_inchikey"),
    both("Identifiers", "InChIKey with double-bond stereo", "inchi.MolToInchiKey(M(BUTENE))", "M(BUTENE).standard_inchikey"),
    both("Identifiers", "InChIKey of a salt", "inchi.MolToInchiKey(M(SALT))", "M(SALT).standard_inchikey"),
    differs("Identifiers", "InChIKey without the InChI library", "inchi.MolToInchiKey(M(ASPIRIN))", "M(ASPIRIN).approximate_inchikey", "`approximate_inchikey` is chematic's own, not Standard InChI. Do not look it up in databases."),

    # --- descriptors --------------------------------------------------------
    descriptor("Molecular weight", "Descriptors.MolWt(m)", "m.mw"),
    descriptor("Exact mass", "Descriptors.ExactMolWt(m)", "m.exact_mass"),
    descriptor("Crippen logP", "Crippen.MolLogP(m)", "m.logp"),
    descriptor("Molar refractivity", "Crippen.MolMR(m)", "m.molar_refractivity"),
    descriptor("TPSA", "rdMolDescriptors.CalcTPSA(m)", "m.rdkit_tpsa"),
    descriptor("H-bond donors", "rdMolDescriptors.CalcNumHBD(m)", "m.hbd"),
    descriptor("H-bond acceptors", "rdMolDescriptors.CalcNumHBA(m)", "m.rdkit_hba"),
    descriptor("Rotatable bonds", "rdMolDescriptors.CalcNumRotatableBonds(m)", "m.rotatable_bonds"),
    descriptor("Fraction of sp3 carbons", "rdMolDescriptors.CalcFractionCSP3(m)", "m.fsp3", "CAFFEINE"),
    descriptor("Ring count", "rdMolDescriptors.CalcNumRings(m)", "m.ring_count", "CAFFEINE"),
    descriptor("Aromatic ring count", "rdMolDescriptors.CalcNumAromaticRings(m)", "m.aromatic_ring_count", "CAFFEINE"),
    descriptor("Stereocentre count", "rdMolDescriptors.CalcNumAtomStereoCenters(m)", "m.num_stereocenters", "ALANINE"),
    descriptor("Formal charge", "Chem.GetFormalCharge(m)", "m.formal_charge", '"C[NH3+]"'),
    descriptor("QED", "QED.qed(m)", "m.qed"),
    both("Descriptors", "Full RDKit descriptor list, one value", "Descriptors.CalcMolDescriptors(M(ASPIRIN))['BertzCT']", "M(ASPIRIN).rdkit_descriptors()['BertzCT']"),
    both("Descriptors", "Full RDKit descriptor list, fragment counts", "Descriptors.CalcMolDescriptors(M(ASPIRIN))['fr_COO']", "M(ASPIRIN).rdkit_descriptors()['fr_COO']"),
    both("Descriptors", "Gasteiger charges", 'm = M("CCO")\nAllChem.ComputeGasteigerCharges(m)\n[a.GetDoubleProp("_GasteigerCharge") for a in m.GetAtoms()]', 'M("CCO").gasteiger_charges()'),

    # --- fingerprints and similarity ----------------------------------------
    both("Fingerprints", "Morgan radius 2 bits (RDKit compatible)", "bits(morgan.GetFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_ecfp4_numpy())"),
    differs("Fingerprints", "Native ECFP4 is a different fingerprint", "bits(morgan.GetFingerprint(M(ASPIRIN)))", "bits(M(ASPIRIN).ecfp4())", "`ecfp4()` hashes differently. Use `rdkit_ecfp4_numpy()` when bits must match RDKit."),
    both("Fingerprints", "Feature Morgan (FCFP)", "bits(rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()).GetFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_fcfp_numpy())"),
    both("Fingerprints", "MACCS keys", "from rdkit.Chem import MACCSkeys\nbits(MACCSkeys.GenMACCSKeys(M(ASPIRIN)))", "[i + 1 for i in on(M(ASPIRIN).maccs_numpy())]", "chematic has 166 keys numbered from 0; RDKit leaves bit 0 unused, so bit i here is RDKit key i + 1."),
    both("Fingerprints", "RDKit path fingerprint", "bits(Chem.RDKFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_rdk_fp_numpy())"),
    both("Fingerprints", "Pattern fingerprint", "bits(Chem.PatternFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_pattern_fp_numpy())"),
    both("Fingerprints", "Layered fingerprint", "bits(Chem.LayeredFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_layered_fp_numpy())"),
    both("Fingerprints", "Topological torsion fingerprint", "bits(rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=2048).GetFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_torsion_fp_numpy())"),
    both("Fingerprints", "Atom-pair fingerprint", "bits(rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048).GetFingerprint(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_atom_pair_fp_numpy())"),
    both("Fingerprints", "Avalon fingerprint", "from rdkit.Avalon import pyAvalonTools\nbits(pyAvalonTools.GetAvalonFP(M(ASPIRIN)))", "on(M(ASPIRIN).rdkit_avalon_fp_numpy(512))"),
    both("Fingerprints", "Morgan sparse counts", "fp = rdFingerprintGenerator.GetMorganGenerator(radius=2).GetSparseCountFingerprint(M(ASPIRIN))\nsorted(fp.GetNonzeroElements().items())", "sorted(M(ASPIRIN).rdkit_morgan_sparse_counts().items())"),
    both("Similarity", "Tanimoto of two molecules", "DataStructs.TanimotoSimilarity(morgan.GetFingerprint(M(ASPIRIN)), morgan.GetFingerprint(M(CAFFEINE)))", "a = M(ASPIRIN).rdkit_ecfp4_numpy().astype(bool)\nb = M(CAFFEINE).rdkit_ecfp4_numpy().astype(bool)\nfloat((a & b).sum() / (a | b).sum())"),
    both("Similarity", "Similarity of one query to a library", "q = morgan.GetFingerprint(M(ASPIRIN))\nDataStructs.BulkTanimotoSimilarity(q, [morgan.GetFingerprint(M(s)) for s in LIBRARY])", "q = M(ASPIRIN).rdkit_ecfp4_numpy().astype(bool)\nlib = np.stack([M(s).rdkit_ecfp4_numpy() for s in LIBRARY]).astype(bool)\n((lib & q).sum(1) / (lib | q).sum(1)).tolist()"),
    both("Similarity", "Dice similarity", "DataStructs.DiceSimilarity(morgan.GetFingerprint(M(ASPIRIN)), morgan.GetFingerprint(M(CAFFEINE)))", "a = M(ASPIRIN).rdkit_ecfp4_numpy().astype(bool)\nb = M(CAFFEINE).rdkit_ecfp4_numpy().astype(bool)\nfloat(2 * (a & b).sum() / (a.sum() + b.sum()))"),
    both("Similarity", "Butina clustering", "from rdkit.ML.Cluster import Butina\nfps = [morgan.GetFingerprint(M(s)) for s in LIBRARY]\nd = [1 - x for i in range(1, len(fps)) for x in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])]\n[sorted(c) for c in Butina.ClusterData(d, len(fps), 0.8, isDistData=True)]",
         "fps = [M(s).rdkit_ecfp4_numpy().astype(bool) for s in LIBRARY]\nd = [1 - float((fps[i] & fps[j]).sum() / (fps[i] | fps[j]).sum()) for i in range(1, len(fps)) for j in range(i)]\n[sorted(c) for c in chematic.butina_cluster_distances(d, len(fps), 0.8)]"),

    # --- substructure -------------------------------------------------------
    both("Substructure", "Has a substructure", 'M(ASPIRIN).HasSubstructMatch(Chem.MolFromSmarts("C(=O)O"))', 'M(ASPIRIN).has_substructure("C(=O)O")'),
    both("Substructure", "All matches", 'sorted(sorted(m) for m in M(ASPIRIN).GetSubstructMatches(Chem.MolFromSmarts("C=O")))', 'sorted(sorted(m) for m in M(ASPIRIN).find_matches("C=O"))'),
    both("Substructure", "Aromatic ring query", 'len(M(ASPIRIN).GetSubstructMatches(Chem.MolFromSmarts("c1ccccc1")))', 'len(M(ASPIRIN).find_matches("c1ccccc1"))'),
    both("Substructure", "Recursive SMARTS", 'len(M(ASPIRIN).GetSubstructMatches(Chem.MolFromSmarts("[$(OC=O)]")))', 'len(M(ASPIRIN).find_matches("[$(OC=O)]"))'),
    both("Substructure", "Ring and degree primitives", 'len(M(CAFFEINE).GetSubstructMatches(Chem.MolFromSmarts("[nR2,nD3]")))', 'len(M(CAFFEINE).find_matches("[nR2,nD3]"))'),
    both("Substructure", "Chiral query", 'M(ALANINE).HasSubstructMatch(Chem.MolFromSmarts("C[C@H](N)C(=O)O"), useChirality=True)', 'M(ALANINE).has_substructure("C[C@H](N)C(=O)O", use_chirality=True)'),
    both("Substructure", "Compiled query reused", 'q = Chem.MolFromSmarts("[OX2H]")\n[M(s).HasSubstructMatch(q) for s in LIBRARY]', 'q = chematic.compile_smarts("[OX2H]")\n[q.matches(M(s)) for s in LIBRARY]'),
    both("Substructure", "PAINS filter", 'from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams\np = FilterCatalogParams()\np.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)\nc = FilterCatalog(p)\n[not c.HasMatch(M(s)) for s in LIBRARY]', '[M(s).pains_passes for s in LIBRARY]'),
    structure("Substructure", "Delete a substructure", 'Chem.MolToSmiles(AllChem.DeleteSubstructs(M("CCOC(C)=O"), Chem.MolFromSmarts("C(C)=O")))', 'chematic.delete_substructs(M("CCOC(C)=O"), "C(C)=O").smiles'),
    structure("Substructure", "Replace a substructure", '[Chem.MolToSmiles(m) for m in AllChem.ReplaceSubstructs(M("CCO"), Chem.MolFromSmarts("[OH]"), M("N"), replaceAll=True)]', '[m.smiles for m in chematic.replace_substructs(M("CCO"), "[OH]", M("N"), replace_all=True)]'),
    structure("Substructure", "Murcko scaffold", "from rdkit.Chem.Scaffolds import MurckoScaffold\nChem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(M(ASPIRIN)))", "M(ASPIRIN).scaffold().smiles"),
    structure("Substructure", "BRICS fragments", "from rdkit.Chem import BRICS\nsorted(BRICS.BRICSDecompose(M(ASPIRIN)))", "sorted(set(chematic.break_brics_bonds(M(ASPIRIN)).smiles.split('.')))"),
    differs("Substructure", "Native BRICS fragments are not RDKit's", "from rdkit.Chem import BRICS\nsorted(BRICS.BRICSDecompose(M(ASPIRIN)))", "sorted(f.smiles for f in M(ASPIRIN).brics_fragments())", "`Mol.brics_fragments()` is chematic's own rule set. Use `chematic.break_brics_bonds` for RDKit's BRICS."),

    # --- MCS ----------------------------------------------------------------
    both("MCS", "Size of the maximum common substructure", 'r = rdFMCS.FindMCS([M("c1ccccc1CC"), M("c1ccccc1CCO")])\n(r.numAtoms, r.numBonds)', 'q, timed_out = chematic.find_mcs_smarts_checked([M("c1ccccc1CC"), M("c1ccccc1CCO")])\nfrom rdkit import Chem\np = Chem.MolFromSmarts(q)\n(p.GetNumAtoms(), p.GetNumBonds())'),
    both("MCS", "Rings only match rings", 'r = rdFMCS.FindMCS([M("c1ccccc1CC"), M("C1CCCCC1CC")], ringMatchesRingOnly=True, completeRingsOnly=True)\n(r.numAtoms, r.numBonds)', 'q, _ = chematic.find_mcs_smarts_checked([M("c1ccccc1CC"), M("C1CCCCC1CC")], ring_matches_ring_only=True, complete_rings_only=True)\nif q is None:\n    r = (0, 0)\nelse:\n    from rdkit import Chem\n    p = Chem.MolFromSmarts(q)\n    r = (p.GetNumAtoms(), p.GetNumBonds())\nr'),

    # --- reactions ----------------------------------------------------------
    structure("Reactions", "Run a reaction SMARTS", 'r = AllChem.ReactionFromSmarts("[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]")\nsorted({Chem.CanonSmiles(Chem.MolToSmiles(p[0])) for p in r.RunReactants((M("CC(=O)O"), M("NCC")))})', 'sorted({m.smiles if hasattr(m, "smiles") else m for p in chematic.run_smirks("[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]", [M("CC(=O)O"), M("NCC")]) for m in (p if isinstance(p, list) else [p])})'),

    # --- standardisation ----------------------------------------------------
    structure("Standardisation", "Keep the largest fragment", "Chem.MolToSmiles(rdMolStandardize.LargestFragmentChooser().choose(M(SALT)))", "M(SALT).rdkit_largest_fragment().smiles"),
    structure("Standardisation", "Neutralise charges", 'Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(M("CC(=O)[O-]")))', 'M("CC(=O)[O-]").rdkit_uncharge().smiles'),
    structure("Standardisation", "Fragment parent", "Chem.MolToSmiles(rdMolStandardize.FragmentParent(M(SALT)))", "M(SALT).rdkit_fragment_parent().smiles"),
    structure("Standardisation", "Charge parent", "Chem.MolToSmiles(rdMolStandardize.ChargeParent(M(SALT)))", "M(SALT).rdkit_charge_parent().smiles"),
    structure("Standardisation", "Canonical tautomer", 'Chem.MolToSmiles(rdMolStandardize.TautomerEnumerator().Canonicalize(M("Oc1ccccn1")))', 'M("Oc1ccccn1").rdkit_canonical_tautomer()'),
    structure("Standardisation", "All tautomers", 'sorted(Chem.MolToSmiles(t) for t in rdMolStandardize.TautomerEnumerator().Enumerate(M("Oc1ccccn1")))', 'M("Oc1ccccn1").rdkit_tautomers()'),
    structure("Standardisation", "Remove stereochemistry", "m = M(ALANINE)\nChem.RemoveStereochemistry(m)\nChem.MolToSmiles(m)", "M(ALANINE).remove_stereo().smiles"),
    structure("Standardisation", "Remove isotope labels", 'm = M("[13CH3]CO")\nfor a in m.GetAtoms():\n    a.SetIsotope(0)\nChem.MolToSmiles(m)', 'M("[13CH3]CO").remove_isotopes().smiles'),

    # --- stereochemistry ----------------------------------------------------
    both("Stereochemistry", "CIP label of a centre", "from rdkit.Chem import rdCIPLabeler\nm = M(ALANINE)\nrdCIPLabeler.AssignCIPLabels(m)\n[(a.GetIdx(), a.GetProp('_CIPCode')) for a in m.GetAtoms() if a.HasProp('_CIPCode')]", "[(x['atom_idx'], x['descriptor']) for x in M(ALANINE).cip_stereo()]"),
    both("Stereochemistry", "Enumerate stereoisomers", "from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers\nlen(list(EnumerateStereoisomers(M('CC(O)C(N)C'))))", "len(M('CC(O)C(N)C').enumerate_stereoisomers())"),
    both("Stereochemistry", "Unassigned centres", "len([c for c in Chem.FindMolChiralCenters(M('CC(O)CC'), includeUnassigned=True) if c[1] == '?'])", "M('CC(O)CC').num_unspecified_stereocenters"),

    # --- 2D and 3D ----------------------------------------------------------
    differs("2D and 3D", "Draw an SVG", "from rdkit.Chem.Draw import rdMolDraw2D\nd = rdMolDraw2D.MolDraw2DSVG(300, 200)\nd.DrawMolecule(M(ASPIRIN))\nd.FinishDrawing()\nd.GetDrawingText()", "M(ASPIRIN).svg()", "Both draw the molecule; layout and styling differ."),
    both("2D and 3D", "Seeded ETKDG coordinates", 'm = Chem.AddHs(M("CCO"))\np = AllChem.ETKDGv3()\np.randomSeed = 42\nAllChem.EmbedMolecule(m, p)\nnp.round(m.GetConformer().GetPositions(), 2).tolist()', 'r = M("CCO").add_hydrogens().rdkit_embed(random_seed=42)\nnp.round(np.array(r), 2).tolist()'),
    both("2D and 3D", "Radius of gyration of given coordinates", 'from rdkit.Chem import Descriptors3D\nm = Chem.AddHs(M("CCO"))\np = AllChem.ETKDGv3()\np.randomSeed = 42\nAllChem.EmbedMolecule(m, p)\nDescriptors3D.RadiusOfGyration(m)', 'm = M("CCO").add_hydrogens()\nm.radius_of_gyration(m.rdkit_embed(random_seed=42))'),
    both("2D and 3D", "Topological distance matrix", 'Chem.GetDistanceMatrix(M("CCOC")).tolist()', 'M("CCOC").rdkit_distance_matrix()'),
    both("2D and 3D", "Adjacency matrix", 'Chem.GetAdjacencyMatrix(M("CCOC")).tolist()', 'M("CCOC").rdkit_adjacency_matrix()'),

    # --- data frames and batches --------------------------------------------
    both("pandas and Polars", "Descriptor table with pandas", "import pandas as pd\ndf = pd.DataFrame({'smiles': LIBRARY})\ndf['mw'] = [Descriptors.MolWt(M(s)) for s in df.smiles]\ndf.mw.tolist()", "import pandas as pd\ndf = pd.DataFrame({'smiles': LIBRARY})\ndf['mw'] = [M(s).mw for s in df.smiles]\ndf.mw.tolist()"),
    both("pandas and Polars", "Descriptor table with Polars", "import polars as pl\ndf = pl.DataFrame({'smiles': LIBRARY})\ndf.with_columns(pl.col('smiles').map_elements(lambda s: M(s).GetNumAtoms(), return_dtype=pl.Int64).alias('n'))['n'].to_list()", "import polars as pl\ndf = pl.DataFrame({'smiles': LIBRARY})\ndf.with_columns(pl.col('smiles').map_elements(lambda s: M(s).heavy_atoms, return_dtype=pl.Int64).alias('n'))['n'].to_list()"),
    both("pandas and Polars", "Fingerprint matrix for machine learning", "np.stack([morgan.GetFingerprintAsNumPy(M(s)) for s in LIBRARY]).astype(int).tolist()", "np.stack([M(s).rdkit_ecfp4_numpy() for s in LIBRARY]).astype(int).tolist()"),
    structure("Batches", "Canonical SMILES in one call", "[Chem.MolToSmiles(M(s)) for s in LIBRARY]", "chematic.bulk.rdkit_smiles(LIBRARY)"),
    both("Batches", "Bad rows keep their position", "[M(s) is None for s in ['CCO', 'C1CC', 'CCN']]", "r = chematic.bulk.rdkit_smiles(['CCO', 'C1CC', 'CCN'])\n[x is None for x in r]"),
    differs("Jupyter", "A molecule draws itself in a notebook", "hasattr(M(ASPIRIN), '_repr_svg_')", "hasattr(M(ASPIRIN), '_repr_svg_')", "RDKit needs `from rdkit.Chem.Draw import IPythonConsole` first; chematic molecules draw themselves."),

    # --- the compatibility module -------------------------------------------
    both("rdkit_compat", "Change only the import", 'm = Chem.MolFromSmiles(ASPIRIN)\n(Descriptors.MolWt(m), Descriptors.TPSA(m), Descriptors.NumHDonors(m))', 'from chematic import rdkit_compat as Chem\nfrom chematic.rdkit_compat import Descriptors\nm = Chem.MolFromSmiles(ASPIRIN)\n(Descriptors.MolWt(m), Descriptors.TPSA(m), Descriptors.NumHDonors(m))'),
    both("rdkit_compat", "Atom and bond loops", 'm = M(ALANINE)\n([a.GetSymbol() for a in m.GetAtoms()], [str(b.GetBondType()) for b in m.GetBonds()])', 'from chematic import rdkit_compat as C\nm = C.MolFromSmiles(ALANINE)\n([a.GetSymbol() for a in m.GetAtoms()], [str(b.GetBondType()) for b in m.GetBonds()])'),
    both("rdkit_compat", "Ring information", 'sorted(len(r) for r in M(CAFFEINE).GetRingInfo().AtomRings())', 'from chematic import rdkit_compat as C\nsorted(len(r) for r in C.MolFromSmiles(CAFFEINE).GetRingInfo().AtomRings())'),
    both("rdkit_compat", "Substructure matches", 'len(M(ASPIRIN).GetSubstructMatches(Chem.MolFromSmarts("C=O")))', 'from chematic import rdkit_compat as C\nlen(C.MolFromSmiles(ASPIRIN).GetSubstructMatches(C.MolFromSmarts("C=O")))'),
    both("rdkit_compat", "Invalid input returns None", 'Chem.MolFromSmiles("C1CC") is None', 'from chematic import rdkit_compat as C\nC.MolFromSmiles("C1CC") is None'),
    both("rdkit_compat", "Edit with RWMol", 'w = Chem.RWMol(M("CC"))\ni = w.AddAtom(Chem.Atom("O"))\nw.AddBond(1, i, Chem.BondType.SINGLE)\nm = w.GetMol()\nChem.SanitizeMol(m)\nrdMolDescriptors.CalcMolFormula(m)', 'from chematic import rdkit_compat as C\nw = C.RWMol(C.MolFromSmiles("CC"))\ni = w.AddAtom(8)\nw.AddBond(1, i, C.BondType.SINGLE)\nw.GetMol()._mol.formula'),
]
