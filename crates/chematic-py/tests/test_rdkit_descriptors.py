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


@pytest.mark.parametrize(("smiles", "expected"), [
    ("[*-]", 0.00054857991),
    ("[*+]", -0.00054857991),
    ("[13*-]", 0.00054857991),
    ("C[*-]", 15.02402367591),
    ("[NH4+].[*-]", 18.034374128),
])
def test_charged_wildcard_exact_mass(smiles, expected):
    actual = chematic.from_smiles(smiles).rdkit_descriptors()["ExactMolWt"]
    assert math.isclose(actual, expected, rel_tol=0, abs_tol=1e-11)


@pytest.mark.parametrize(("smiles", "chi0n", "chi0v"), [
    ("[BH4-]", 1.5258789064276357e-5, 1.5258789064276357e-5),
    ("[*H2]", 1.5258789066052714e-5, 0.0),
    ("[AlH4-]", 1.5258789064276357e-5, 4.577636719282907e-5),
    ("[BH4-][Na+]", 1.0000152587890643, 3.0000152587890643),
])
def test_chi_connectivity_unsigned_valence_delta(smiles, chi0n, chi0v):
    actual = chematic.from_smiles(smiles).rdkit_descriptors()
    assert math.isclose(actual["Chi0n"], chi0n, rel_tol=0, abs_tol=1e-12)
    assert math.isclose(actual["Chi0v"], chi0v, rel_tol=0, abs_tol=1e-12)


def test_dative_donor_hybridization_and_partial_charges():
    mol = chematic.from_smiles("[OH2]->[Mg](<-[OH2])(<-[OH2])<-[OH2]")
    # RDKit 2026.09.3: the oxygen atoms are sp3 despite the dative bonds.
    assert sorted(mol.find_matches("[O^3]")) == [[0], [2], [3], [4]]
    charges = mol.gasteiger_charges()
    for actual, expected in zip(charges, [-0.5313281215650048, 1.0497905163076842,
                                           -0.5313281215650048, -0.5313281215650048,
                                           -0.5313281215650048]):
        assert math.isclose(actual, expected, rel_tol=0, abs_tol=1e-12)
    values = mol.rdkit_descriptors()
    assert math.isclose(values["MinPartialCharge"], charges[0], rel_tol=0, abs_tol=1e-12)
    assert math.isclose(values["MaxPartialCharge"], charges[1], rel_tol=0, abs_tol=1e-12)


@pytest.mark.parametrize(("smiles", "sp_atoms"), [
    ("c1c#cccc1", [[1], [2]]),
    ("c1cc#ccn1", [[2], [3]]),
])
def test_aromatic_triple_bond_atoms_are_sp(smiles, sp_atoms):
    assert sorted(chematic.from_smiles(smiles).find_matches("[*^1]")) == sp_atoms


def test_aromatic_triple_bond_descriptor_values():
    # RDKit 2026.09.3: aromatic atom flags coexist with triple bond order.
    mol = chematic.from_smiles("c1c#cccc1")
    assert math.isclose(mol.gasteiger_charges()[1], -0.0702459425476241, abs_tol=1e-12)
    values = mol.rdkit_descriptors()
    assert math.isclose(values["BCUT2D_MWHI"], 13.579171457891931, abs_tol=1e-9)
    assert values["fr_benzene"] == 0


def test_qed_descriptor_list_preserves_aromatic_triple_bond():
    mol = chematic.from_smiles("CC1=c2c#cc(N)cc2=NS(N(C)C)=C1")
    expected = 0.6824683878918587  # RDKit 2026.09.3
    assert math.isclose(mol.qed, expected, rel_tol=0, abs_tol=1e-12)
    assert math.isclose(mol.rdkit_descriptors()["qed"], expected, rel_tol=0, abs_tol=1e-12)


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


@pytest.mark.parametrize("smiles", [
    "CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10",
    "CN(C)C[C-]12->[Fe+2]3456789([C]%10=[C]3[C-]4[C]5=[C]%106)[C](=[C]17)[C]8=[C]29",
])
def test_ferrocene_morgan_density(smiles):
    # Sparse environment counts from RDKit 2026.09.3, divided by 15 heavy atoms.
    mol = chematic.from_smiles(smiles)
    values = mol.rdkit_descriptors()
    for radius, count in [(1, 16), (2, 25), (3, 28)]:
        assert math.isclose(values[f"FpDensityMorgan{radius}"], count / 15, rel_tol=1e-12)
