import pytest

import chematic


def test_scaffold_split_groups_and_reports_sizes():
    smiles = ["c1ccccc1", "Cc1ccccc1", "C1CCCCC1", "CC", "CCO"]
    result = chematic.scaffold_split(smiles, fractions=(0.6, 0.2, 0.2), seed=42)
    assert result == chematic.scaffold_split(smiles, fractions=(0.6, 0.2, 0.2), seed=42)
    groups = [result[k] for k in ("train", "validation", "test")]
    assert sorted(i for group in groups for i in group) == list(range(5))
    assert any(0 in group and 1 in group for group in groups)
    assert any(3 in group and 4 in group for group in groups)
    assert result["sizes"] == [len(group) for group in groups]
    assert result["scaffold_count"] == 3


def test_scaffold_split_rejects_invalid_input_with_index():
    with pytest.raises(ValueError, match="index 1"):
        chematic.scaffold_split(["CC", "not a SMILES"])
    with pytest.raises(ValueError, match="InvalidFractions"):
        chematic.scaffold_split([], fractions=(0.2, 0.2, 0.2))


def test_scaffold_groups_against_rdkit():
    chem = pytest.importorskip("rdkit.Chem")
    murcko = pytest.importorskip("rdkit.Chem.Scaffolds.MurckoScaffold")
    smiles = ["c1ccccc1", "Cc1ccccc1", "c1ccncc1", "Cc1ccncc1",
              "C1CCCCC1", "CC1CCCCC1", "C1CCOCC1", "CC", "CCO"]
    keys = [murcko.MurckoScaffoldSmiles(mol=chem.MolFromSmiles(s)) for s in smiles]
    result = chematic.scaffold_split(smiles, fractions=(0.34, 0.33, 0.33), seed=17)
    destinations = {i: k for k in ("train", "validation", "test") for i in result[k]}
    for i in range(len(smiles)):
        for j in range(i):
            if keys[i] == keys[j]:
                assert destinations[i] == destinations[j], (smiles[i], smiles[j])
    assert result["scaffold_count"] == len(set(keys))
