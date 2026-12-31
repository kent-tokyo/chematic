"""The RDKit modules of ``chematic.rdkit_compat``: InChI, scaffolds,
standardization, BRICS, RECAP, FMCS, reactions and RDLogger."""
import pytest

from chematic.rdkit_compat import AllChem, Chem, RDLogger
from chematic.rdkit_compat.Chem import BRICS, Recap, rdFMCS
from chematic.rdkit_compat.Chem.MolStandardize import rdMolStandardize
from chematic.rdkit_compat.Chem.Scaffolds import MurckoScaffold

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


def mol(smiles):
    return Chem.MolFromSmiles(smiles)


def test_inchi_round_trip():
    inchi = Chem.MolToInchi(mol(ASPIRIN))
    assert inchi.startswith("InChI=1S/C9H8O4/")
    assert Chem.MolToInchiKey(mol(ASPIRIN)) == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
    assert Chem.MolFromInchi(inchi).GetNumAtoms() == 13
    assert Chem.MolFromInchi("not an InChI") is None
    with pytest.raises(NotImplementedError):
        Chem.MolFromInchi(inchi, sanitize=False)


def test_murcko_scaffold():
    assert MurckoScaffold.MurckoScaffoldSmiles(ASPIRIN) == "c1ccccc1"
    assert MurckoScaffold.GetScaffoldForMol(mol("CCO")).GetNumAtoms() == 0


def test_standardization():
    salt = mol("CC(=O)[O-].[Na+]")
    assert rdMolStandardize.FragmentParent(salt).GetNumAtoms() == 4
    assert rdMolStandardize.Uncharger().uncharge(salt).GetNumAtoms() == 5
    with pytest.raises(NotImplementedError):
        rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
    with pytest.raises(NotImplementedError):
        rdMolStandardize.Cleanup(mol("N#C[S-].[Co+2]12(NCCN1)NCCN2"))


def test_brics_and_recap():
    assert BRICS.BRICSDecompose(mol(ASPIRIN)) == {
        "[1*]C(C)=O", "[16*]c1ccccc1[16*]", "[3*]O[3*]", "[6*]C(=O)O"}
    assert [labels for _, labels in BRICS.FindBRICSBonds(mol(ASPIRIN))] == [
        ("1", "3"), ("3", "16"), ("6", "16")]
    assert "*C(C)=O" in Recap.RecapDecompose(mol(ASPIRIN)).GetLeaves()


def test_fmcs():
    pair = [mol(ASPIRIN), mol("OC(=O)c1ccccc1O")]
    result = rdFMCS.FindMCS(pair)
    assert (result.numAtoms, result.numBonds, result.canceled) == (10, 10, False)
    assert all(m.HasSubstructMatch(result.queryMol) for m in pair)
    with pytest.raises(NotImplementedError):
        rdFMCS.FindMCS(pair, maximizeBonds=False)


def test_reaction():
    reaction = AllChem.ReactionFromSmarts("[C:1](=[O:2])[OH]>>[C:1](=[O:2])NC")
    assert reaction.GetNumReactantTemplates() == 1
    ((product,),) = reaction.RunReactants((mol("CC(=O)O"),))
    assert product.GetNumAtoms() == 5
    with pytest.raises(NotImplementedError):
        AllChem.ReactionFromSmarts("[C:1]>O>[C:1]")


def test_logger_calls_do_nothing():
    RDLogger.DisableLog("rdApp.*")
    RDLogger.logger().setLevel(RDLogger.CRITICAL)
