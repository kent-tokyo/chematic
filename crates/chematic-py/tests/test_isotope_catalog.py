import pytest
import chematic


def test_catalog_mass_abundance_and_invalid_number():
    carbon = chematic.isotope_catalog(6)
    assert carbon == sorted(carbon)
    assert len(carbon) > 2
    isotope_12 = next(row for row in carbon if row[0] == 12)
    assert isotope_12[1] == 12.0
    assert 0.98 < isotope_12[2] < 1.0
    assert any(abundance is None for _, _, abundance in carbon)
    assert all(abundance is None for _, _, abundance in chematic.isotope_catalog(43))
    with pytest.raises(ValueError):
        chematic.isotope_catalog(0)
    with pytest.raises(ValueError):
        chematic.isotope_catalog(119)
