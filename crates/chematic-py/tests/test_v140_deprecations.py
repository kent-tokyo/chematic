import warnings

import pytest

import chematic


def test_approximate_sa_score_matches_sa_score():
    mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert mol.approximate_sa_score == mol.sa_score


@pytest.mark.parametrize(
    "call",
    [
        lambda m: m.conformer_ensemble(1),
        lambda m: m.etkdg_embed_multiple_confs_mixed_checked_diagnostics(1),
        lambda m: m.etkdg_embed_multiple_confs_mixed_checked_with_fallback(1),
    ],
    ids=["conformer_ensemble", "diagnostics", "with_fallback"],
)
def test_deprecated_3d_method_warns_at_the_caller(call):
    mol = chematic.from_smiles("CCO").add_hydrogens()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        call(mol)
    (warning,) = [w for w in caught if w.category is DeprecationWarning]
    assert warning.filename == __file__
