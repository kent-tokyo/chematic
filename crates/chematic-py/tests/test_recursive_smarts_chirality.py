import chematic


def test_recursive_smarts_chirality_uses_mapped_neighbor_parity():
    trans = chematic.from_smiles("C1[C@H]2[C@@H](C2)C1")
    cis = chematic.from_smiles("C1[C@H]2[C@H](C2)C1")
    query = "[$(C1[C@H]2[C@@H](C2)C1)]"

    assert trans.has_substructure(query, use_chirality=True)
    assert not cis.has_substructure(query, use_chirality=True)
    assert trans.find_matches(query, use_chirality=True)
    assert not cis.find_matches(query, use_chirality=True)


def test_recursive_smarts_chirality_can_still_be_ignored_explicitly():
    cis = chematic.from_smiles("C1[C@H]2[C@H](C2)C1")
    query = "[$(C1[C@H]2[C@@H](C2)C1)]"

    assert cis.has_substructure(query, use_chirality=False)
    assert cis.find_matches(query, use_chirality=False)


def test_stereo_marks_are_matched_by_default_everywhere():
    left, right = "N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O"
    mol = chematic.from_smiles(right)
    results = [
        mol.has_substructure(left),
        bool(mol.find_matches(left)),
        bool(mol.find_cxsmarts_matches(left)),
        chematic.smarts_match(left, mol),
        bool(chematic.smarts_find(left, mol)),
        chematic.SmartsQuery(left).matches(mol),
        chematic.SmartsSet([left]).has_match(mol),
        chematic.bulk.substructure_search(left, [right])[0],
        bool(chematic.bulk.substructure_match(left, [mol])),
        mol.explain_substructure(left).status == "matched",
    ]
    assert results == [False] * len(results)
    assert mol.has_substructure(right)
    assert mol.has_substructure(left, use_chirality=False)
    assert chematic.smarts_match(left, mol, use_chirality=False)
    assert chematic.smarts_find(left, mol, use_chirality=False)
    assert chematic.bulk.substructure_search(left, [right], use_chirality=False) == [True]
    assert chematic.bulk.substructure_match(left, [mol], use_chirality=False) == [0]
    assert not chematic.from_smiles("F/C=C\\F").has_substructure("F/C=C/F")


def test_rdkit_facade_ignores_stereo_unless_asked():
    from chematic import rdkit_compat as Chem

    mol = Chem.MolFromSmiles("N[C@H](C)C(=O)O")
    query = Chem.MolFromSmarts("N[C@@H](C)C(=O)O")
    assert mol.HasSubstructMatch(query)
    assert mol.GetSubstructMatches(query) == ((0, 1, 2, 3, 4, 5),)
    assert not mol.HasSubstructMatch(query, useChirality=True)
    assert mol.GetSubstructMatches(query, useChirality=True) == ()
