from chematic import rdkit_compat as Chem
from chematic.rdkit_compat import AllChem, DataStructs, rdBase, rdChemReactions
from chematic.rdkit_compat.DataStructs import cDataStructs


def test_log_switches_do_nothing():
    rdBase.DisableLog("rdApp.*")
    rdBase.EnableLog("rdApp.*")
    with rdBase.BlockLogs():
        assert Chem.MolFromSmiles("CCO") is not None


def test_other_module_paths_name_the_same_objects():
    assert Chem.rdchem.Conformer is Chem.Conformer
    assert cDataStructs.ExplicitBitVect is Chem.ExplicitBitVect
    mol = AllChem.MolFromSmiles("CCO")
    fp = AllChem.RDKFingerprint(mol)
    assert cDataStructs.TanimotoSimilarity(fp, fp) == DataStructs.TanimotoSimilarity(fp, fp) == 1.0
    assert rdChemReactions.ReactionFromSmarts("[C:1]O>>[C:1]N") is not None


def test_chiral_tag_constants():
    atom = Chem.MolFromSmiles("CCO").GetAtomWithIdx(0)
    assert atom.GetChiralTag() == Chem.CHI_UNSPECIFIED


def test_avalon_module_path():
    from chematic.rdkit_compat.Avalon import pyAvalonTools

    assert pyAvalonTools.GetAvalonFP(Chem.MolFromSmiles("CCO")).GetNumBits() == 512
