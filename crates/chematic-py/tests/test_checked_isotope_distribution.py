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


def test_explicit_evaluated_mass_source_and_default_compatibility():
    iron = chematic.from_smiles('[Fe]')
    default = iron.isotope_distribution(0.0, 100)
    assert default == iron.isotope_distribution(0.0, 100, mass_source='rdkit')
    evaluated = iron.isotope_distribution(0.0, 100, mass_source='nubase2020')
    assert [intensity for _, intensity in default] == [intensity for _, intensity in evaluated]
    assert evaluated[1][0] == pytest.approx(55.93493554, abs=1e-8)
    assert abs(default[1][0] - evaluated[1][0]) > 1e-6

    calcium = chematic.from_smiles('[52Ca]')
    assert calcium.isotope_distribution(mass_source='nubase2020')[0][0] == pytest.approx(
        51.9632136, abs=2e-8
    )
    methane = chematic.from_smiles('[13CH4]')
    first_peak = methane.isotope_distribution(0.0, 100, mass_source='nubase2020')[0][0]
    expected = (chematic.evaluated_nuclide_mass(6, 13)['atomic_mass_u']
                + 4 * chematic.evaluated_nuclide_mass(1, 1)['atomic_mass_u'])
    assert first_peak == pytest.approx(expected, abs=1e-10)
    with pytest.raises(ValueError, match='mass_source'):
        iron.isotope_distribution(mass_source='NUBASE2020')
    with pytest.raises(ValueError, match='UnknownIsotope'):
        chematic.from_smiles('[999Ca]').isotope_distribution(mass_source='nubase2020')
