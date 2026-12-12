import pytest

import chematic


@pytest.mark.parametrize(
    ("smiles", "expected"),
    [
        ("CO.[K]", "C[O-].[K+]"),
        ("C[OH].[K]", "C[O-].[K+]"),
        ("C[O]([H]).[K]", "C[O-].[K+]"),
        ("c1ccccc1[OH].[Na]", "[Na+].[O-]c1ccccc1"),
        ("C[18OH].[Li]", "C[18O-].[Li+]"),
    ],
)
def test_cleanup_alkali_hydroxyl_spelling(smiles, expected):
    result = chematic.from_smiles(smiles).cleanup()
    assert result.rdkit_smiles == expected
    assert result.cleanup().rdkit_smiles == expected


def test_cleanup_leaves_competing_hydroxyl_groups_unchanged():
    result = chematic.from_smiles("C[OH].C[OH].[K]").cleanup()
    assert result.rdkit_smiles == "CO.CO.[K+]"
