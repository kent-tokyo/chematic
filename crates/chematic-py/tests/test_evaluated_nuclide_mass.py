import pytest
import chematic


def test_evaluated_mass_fields_and_source_flags():
    carbon = chematic.evaluated_nuclide_mass(6, 12)
    assert carbon["mass_number"] == 12
    assert carbon["atomic_mass_u"] == 12.0
    calcium = chematic.evaluated_nuclide_mass(20, 52)
    assert calcium["atomic_mass_u"] == pytest.approx(51.9632136, abs=2e-8)
    assert calcium["mass_excess_kev"] == -34266.3
    assert calcium["uncertainty_kev"] == 0.7
    assert calcium["uncertainty_u"] == pytest.approx(0.7 / 931494.10242)
    assert calcium["mass_estimated"] is False
    assert chematic.evaluated_nuclide_mass(5, 6)["mass_estimated"] is True
    assert chematic.evaluated_nuclide_mass(6, 500) is None


@pytest.mark.parametrize("z,a", [(0, 12), (119, 12), (-1, 12), (6, 0), (6, -1), (6, 65536)])
def test_invalid_inputs(z, a):
    with pytest.raises(ValueError):
        chematic.evaluated_nuclide_mass(z, a)
