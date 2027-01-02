import pytest

import chematic


def test_report_matches_charges_and_extrema():
    mol = chematic.from_smiles("CC(=O)[O-]")
    report = mol.gasteiger_report()
    assert report["charges"] == mol.gasteiger_charges()
    assert report["max"] == max(report["charges"])
    assert report["min"] == min(report["charges"])
    assert report["max_abs"] == max(abs(report["max"]), abs(report["min"]))
    assert report["unparameterized_atoms"] == []


def test_inputs_and_batch():
    mol = chematic.from_smiles("CO")
    assert mol.gasteiger_report(iterations=0, initial_charges=[0.5, -0.5])["charges"] == [0.5, -0.5]
    with pytest.raises(ValueError):
        mol.gasteiger_report(parameters=[None])
    reports = chematic.gasteiger_reports([mol, chematic.from_smiles("C")])
    assert [r["charges"] for r in reports] == [
        mol.gasteiger_charges(),
        chematic.from_smiles("C").gasteiger_charges(),
    ]
