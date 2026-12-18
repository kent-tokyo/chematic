import pytest
import chematic


def test_iron_distribution_has_real_isotope_masses():
    peaks = chematic.from_smiles('[Fe]').isotope_distribution()
    assert len(peaks) == 4
    assert 55.9 < max(peaks, key=lambda x: x[1])[0] < 56.0


def test_missing_abundance_and_limits_are_reported():
    with pytest.raises(ValueError, match='UnsupportedElement'):
        chematic.from_smiles('[Tc]').isotope_distribution()
    with pytest.raises(ValueError, match='PeakLimitExceeded'):
        chematic.from_smiles('CC').isotope_distribution(max_peaks=1)
    with pytest.raises(ValueError, match='InvalidResolution'):
        chematic.from_smiles('C').isotope_distribution(resolution=float('nan'))
