"""RDKit `Descriptors.CalcMolDescriptors` parity of `Mol.rdkit_descriptors`."""
import math

import pytest

import chematic


def test_names_and_order():
    names = chematic.RDKIT_DESCRIPTOR_NAMES
    assert len(names) == 217 and len(set(names)) == 217
    d = chematic.from_smiles("CCO").rdkit_descriptors()
    assert tuple(d) == names
    assert all(isinstance(v, float) for v in d.values())


# RDKit 2026.09.3 values for aspirin.
ASPIRIN = {
    "MaxAbsEStateIndex": 10.611948223733938,
    "SPS": 9.307692307692308,
    "BCUT2D_MWHI": 16.53611122125433,
    "Ipc": 729.6807528797531,
    "Chi2n": 2.3949556783206725,
    "VSA_EState4": -0.01601851851851821,
    "FpDensityMorgan2": 1.9230769230769231,
    "fr_ester": 1.0,
}


@pytest.mark.parametrize("smiles", ["CC(=O)Oc1ccccc1C(=O)O", "CC(=O)OC1=CC=CC=C1C(=O)O"])
def test_aspirin_matches_rdkit(smiles):
    d = chematic.from_smiles(smiles).rdkit_descriptors()
    for name, want in ASPIRIN.items():
        assert math.isclose(d[name], want, rel_tol=1e-9), name


def test_against_installed_rdkit():
    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import Descriptors

    if getattr(Chem, "rdBase", None) and not Chem.rdBase.rdkitVersion.startswith("2026.09"):
        pytest.skip("reference values are RDKit 2026.09")
    for smiles in ["c1ccc2ccccc2c1O", "CN1CCC[C@H]1c1cccnc1", "O=C(O)C[N+](C)(C)C"]:
        want = Descriptors.CalcMolDescriptors(Chem.MolFromSmiles(smiles))
        got = chematic.from_smiles(smiles).rdkit_descriptors()
        for name in chematic.RDKIT_DESCRIPTOR_NAMES:
            assert math.isclose(got[name], float(want[name]), rel_tol=1e-6, abs_tol=1e-6), (
                smiles,
                name,
            )
