"""Böttcher molecular complexity (J. Chem. Inf. Model. 2016, 56, 462)."""
import pytest

import chematic


@pytest.mark.parametrize(
    "smiles, expected",
    [
        ("CC(/C=C/C1=CC=CC=C1)=O", 80.60),
        ("C/C=C(C)/C", 19.17),
        ("CC/C=C1CCC[C@H](Br)C/1", 106.97),
    ],
)
def test_reference_scores(smiles, expected):
    assert chematic.from_smiles(smiles).bottcher_complexity == pytest.approx(expected, abs=0.006)


def test_terms_and_spelling_invariance():
    a = chematic.from_smiles("CN(C)C1=CC2=C(C=C1)N=C3C=CC(=CC3=[S+]2)N(C)C")
    b = chematic.from_smiles("CN(c1ccc2c(c1)[s+]c1cc(N(C)C)ccc1n2)C")
    assert a.bottcher_complexity == pytest.approx(b.bottcher_complexity)
    terms = chematic.from_smiles("CC(=O)[O-]").bottcher_complexity_terms()
    assert [t["b"] for t in terms if t["atom"] >= 2] == [1.5, 1.5]
    assert chematic.from_smiles("C").bottcher_complexity == 0.0
