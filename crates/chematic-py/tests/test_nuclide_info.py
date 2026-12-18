import pytest
import chematic


def test_combines_mass_abundance_and_evaluated_lifetimes():
    carbon = chematic.nuclide_info(6)
    c12 = next(row for row in carbon if row['mass_number'] == 12)
    assert c12['mass_da'] == 12.0
    assert c12['natural_abundance'] > 0.98
    assert c12['lifetime']['kind'] == 'stable'
    ne34 = next(row for row in chematic.nuclide_info(10) if row['mass_number'] == 34)
    assert ne34['lifetime']['value'].endswith('#')
    assert any(row['mass_da'] is None and row['lifetime'] is not None for row in chematic.nuclide_info(64))
    with pytest.raises(ValueError):
        chematic.nuclide_info(0)
    with pytest.raises(ValueError):
        chematic.nuclide_info(119)
