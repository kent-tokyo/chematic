"""Public Python contract for resource-bounded approximate isotope peaks."""
import math
import pytest
import chematic


def test_small_exact_and_metadata():
    mol = chematic.from_smiles('O')
    actual = mol.isotope_distribution_approximate(
        bin_width_da=1e-5, max_discarded_probability=0.0,
        max_peaks=10000, max_intermediate_peaks=100000, max_interactions=1000000,
    )
    exact = mol.isotope_distribution(resolution=0.0, max_peaks=10000)
    assert len(actual['peaks']) == len(exact)
    for peak, (mass, intensity) in zip(actual['peaks'], exact):
        assert peak['mass_da'] == pytest.approx(mass, abs=1e-8)
        assert peak['relative_intensity'] == pytest.approx(intensity, abs=1e-10)
        assert peak['probability'] > 0
    assert actual['discarded_probability'] == 0
    assert actual['retained_probability'] == pytest.approx(1.0, abs=1e-12)
    assert actual['mass_error_bound_da'] == pytest.approx(3e-5)
    assert actual['interactions'] > 0


def test_large_molecule_limits_and_failure_are_explicit():
    mol = chematic.from_smiles('C' * 100)
    result = mol.isotope_distribution_approximate(
        bin_width_da=0.01, max_discarded_probability=1e-6,
        max_peaks=128, max_intermediate_peaks=1024, max_interactions=1000000,
    )
    assert len(result['peaks']) <= 128
    assert 0 < result['discarded_probability'] <= 1e-6
    assert result['retained_probability'] + result['discarded_probability'] == pytest.approx(1.0, abs=1e-11)
    assert all(math.isfinite(p['mass_da']) and p['probability'] > 0 for p in result['peaks'])
    with pytest.raises(ValueError, match='budget'):
        chematic.from_smiles('ClCl').isotope_distribution_approximate(max_peaks=1, max_discarded_probability=0.0)
    with pytest.raises(ValueError, match='unavailable'):
        chematic.from_smiles('[Tc]').isotope_distribution_approximate()
    with pytest.raises(ValueError, match='options'):
        mol.isotope_distribution_approximate(bin_width_da=0.0)
