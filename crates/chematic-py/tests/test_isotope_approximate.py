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


def test_evaluated_masses_default_and_work_limits():
    iron = chematic.from_smiles('[Fe]')
    opts = dict(bin_width_da=1e-7, max_discarded_probability=0.0)
    default = iron.isotope_distribution_approximate(**opts)
    assert default == iron.isotope_distribution_approximate(**opts, mass_source='rdkit')
    evaluated = iron.isotope_distribution_approximate(**opts, mass_source='nubase2020')
    assert evaluated['peaks'][1]['mass_da'] == pytest.approx(55.93493554, abs=1e-8)
    assert evaluated['peaks'][1]['relative_intensity'] == 1.0
    assert evaluated['discarded_probability'] == 0.0

    calcium = chematic.from_smiles('[52Ca]')
    assert calcium.isotope_distribution_approximate(**opts, mass_source='nubase2020')['peaks'][0]['mass_da'] == pytest.approx(51.9632136, abs=2e-8)
    methane = chematic.from_smiles('[13CH4]')
    peak = methane.isotope_distribution_approximate(**opts, mass_source='nubase2020')['peaks'][0]
    expected = (chematic.evaluated_nuclide_mass(6, 13)['atomic_mass_u']
                + 4 * chematic.evaluated_nuclide_mass(1, 1)['atomic_mass_u'])
    assert peak['mass_da'] == pytest.approx(expected, abs=1e-10)
    with pytest.raises(ValueError, match='mass_source'):
        iron.isotope_distribution_approximate(mass_source='unknown')
    with pytest.raises(ValueError, match='unavailable'):
        chematic.from_smiles('[999Ca]').isotope_distribution_approximate(mass_source='nubase2020')
    with pytest.raises(ValueError, match='resource limit'):
        methane.isotope_distribution_approximate(max_interactions=1, mass_source='nubase2020')


def test_nubase_natural_tantalum_uses_isomer():
    opts = dict(bin_width_da=1e-7, max_discarded_probability=0.0, mass_source='nubase2020')
    natural = chematic.from_smiles('[Ta]').isotope_distribution_approximate(**opts)['peaks'][0]['mass_da']
    labeled = chematic.from_smiles('[180Ta]').isotope_distribution_approximate(**opts)['peaks'][0]['mass_da']
    ground = chematic.evaluated_nuclide_mass(73, 180)['atomic_mass_u']
    assert labeled == pytest.approx(ground, abs=1e-10)
    assert natural - ground == pytest.approx(75.3 / 931494.10242, abs=1e-10)
    natural_exact = chematic.from_smiles('[Ta]').isotope_distribution(resolution=0.0, mass_source='nubase2020')[0][0]
    labeled_exact = chematic.from_smiles('[180Ta]').isotope_distribution(resolution=0.0, mass_source='nubase2020')[0][0]
    assert natural_exact == pytest.approx(natural, abs=1e-10)
    assert labeled_exact == pytest.approx(ground, abs=1e-10)
