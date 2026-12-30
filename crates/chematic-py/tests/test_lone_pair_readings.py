"""Each function gives its reading of `@` at a centre with a lone pair."""
import pytest

import chematic

# spelling, the same centre spelled so that all toolkits agree, RDKit differs
CASES = [
    ("[S@](=O)(C)CC", "C[S@](=O)CC", True),
    ("C[C@H]1CC[S@+]1[O-]", "C1[S@@+]([O-])[C@@H](C)C1", True),
    ("C[C@H]1CC[S@]1=O", "C1[S@@](=O)[C@@H](C)C1", False),
    ("[S@+]1([O-])CC[C@@H]1C", "C1[S@+]([O-])[C@@H](C)C1", False),
]


@pytest.mark.parametrize("spelling, agreed, rdkit_differs", CASES)
def test_each_function_gives_its_reading(spelling, agreed, rdkit_differs):
    agreed = chematic.from_smiles(agreed).canonical_smiles()
    as_hydrogen = chematic.from_smiles_lone_pair_as_hydrogen(spelling)
    rdkit = chematic.from_smiles_lone_pair_rdkit(spelling)
    assert as_hydrogen.canonical_smiles() == agreed
    assert (rdkit.canonical_smiles() != agreed) is rdkit_differs
    assert rdkit.canonical_smiles() == chematic.from_smiles(spelling).canonical_smiles()


@pytest.mark.parametrize("bad", ["C(", "CO(C)C"])
def test_errors_match_from_smiles(bad):
    errors = []
    for read in (chematic.from_smiles, chematic.from_smiles_lone_pair_as_hydrogen):
        with pytest.raises(chematic.ChematicInputError) as caught:
            read(bad)
        errors.append((caught.value.category, caught.value.code, str(caught.value)))
    assert errors[0] == errors[1]
