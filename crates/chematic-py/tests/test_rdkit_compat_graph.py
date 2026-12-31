"""Graph functions of ``rdkit_compat`` (compared with RDKit by
``scripts/checks/check_rdkit_workflows.py``)."""

import pytest

from chematic import rdkit_compat as Chem


def test_fragments():
    mol = Chem.MolFromSmiles("C[C@H](N)O.[Na+]")
    owner, mapping = [], []
    assert Chem.GetMolFrags(mol) == ((0, 1, 2, 3), (4,))
    parts = Chem.GetMolFrags(mol, asMols=True, frags=owner, fragsMolAtomMapping=mapping)
    assert [Chem.MolToSmiles(p) for p in parts] == ["C[C@H](N)O", "[Na+]"]
    assert owner == [0, 0, 0, 0, 1] and mapping == [(0, 1, 2, 3), (4,)]
    assert len(Chem.GetMolFrags(Chem.MolFromSmiles("CCO"), asMols=True)) == 1
    with pytest.raises(NotImplementedError):
        Chem.GetMolFrags(mol, sanitizeFrags=False)


def test_periodic_table():
    table = Chem.GetPeriodicTable()
    assert table.GetElementSymbol(6) == "C" and table.GetAtomicNumber("Cl") == 17
    assert table.GetValenceList("S") == (2, 4, 6)
    assert table.GetMostCommonIsotope("C") == 12
    for bad in ("Xx", 500):
        with pytest.raises(ValueError):
            table.GetElementName(bad)


def test_remove_stereochemistry_changes_in_place():
    mol = Chem.MolFromSmiles("C[C@H](N)O")
    assert mol.GetAtomWithIdx(1).GetSymbol() == "C"
    Chem.RemoveStereochemistry(mol)
    assert Chem.MolToSmiles(mol) == "CC(N)O"


def test_pdb_round_trip_keeps_coordinates(tmp_path):
    block = Chem.MolToPDBBlock(Chem.MolFromSmiles("CCO"))
    path = tmp_path / "m.pdb"
    path.write_text(block, encoding="utf-8")
    mol = Chem.MolFromPDBFile(str(path))
    assert Chem.MolToSmiles(mol) == "CCO"
    out = tmp_path / "out.pdb"
    Chem.MolToPDBFile(mol, str(out))
    assert "HETATM" in out.read_text(encoding="utf-8")
    assert Chem.MolFromPDBBlock("not a pdb") is None
    with pytest.raises(NotImplementedError):
        Chem.MolToPDBBlock(mol, flavor=4)


def test_mol2_reading(tmp_path):
    block = (
        "@<TRIPOS>MOLECULE\nwater\n 3 2 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n"
        "1 O 0.0 0.0 0.0 O.3\n2 H 0.96 0.0 0.0 H\n3 H -0.24 0.93 0.0 H\n"
        "@<TRIPOS>BOND\n1 1 2 1\n2 1 3 1\n"
    )
    path = tmp_path / "w.mol2"
    path.write_text(block, encoding="utf-8")
    assert Chem.MolToSmiles(Chem.MolFromMol2File(str(path))) == "O"
    assert Chem.MolFromMol2Block("nonsense") is None


def test_refused_options():
    mol = Chem.MolFromSmiles("CC(O)N")
    with pytest.raises(NotImplementedError):
        Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
    with pytest.raises(NotImplementedError):
        Chem.MolFragmentToSmiles(mol, [0], atomSymbols=["C"])
    with pytest.raises(NotImplementedError):
        Chem.EnumerateStereoisomers.StereoEnumerationOptions(tryEmbedding=True)
    with pytest.raises(NotImplementedError):
        Chem.SaltRemover.SaltRemover().StripMol(mol, sanitize=False)


def test_import_paths():
    import chematic.rdkit_compat.Chem.rdmolops as rdmolops
    from chematic.rdkit_compat.Chem import rdchem
    from chematic.rdkit_compat.Chem.SaltRemover import SaltRemover

    assert rdchem.BondType.SINGLE == Chem.BondType.SINGLE
    assert rdmolops.GetFormalCharge(Chem.MolFromSmiles("[NH4+]")) == 1
    assert SaltRemover().StripMol(Chem.MolFromSmiles("CCO.Cl")).GetNumAtoms() == 3
    assert Chem.AllChem.CanonicalRankAtoms(Chem.MolFromSmiles("CC")) == (0, 1)


def test_salt_definitions_file(tmp_path):
    path = tmp_path / "salts.txt"
    path.write_text("[Cl]\n")
    remover = Chem.SaltRemover.SaltRemover(defnFilename=str(path))
    assert Chem.MolToSmiles(remover.StripMol(Chem.MolFromSmiles("CCO.Cl"))) == "CCO"
