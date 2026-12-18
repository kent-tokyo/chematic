from chematic import elements


def test_element_lookup_and_missing_data():
    iron = elements.get('iron')
    assert iron.name == 'Iron'
    assert iron.symbol == 'Fe'
    assert (iron.atomic_number, iron.period, iron.group) == (26, 4, 8)
    assert iron.electron_configuration
    assert elements.get('FE').symbol == 'Fe'
    assert elements.get('Og').electronegativity is None
    assert elements.get('nonsense') is None
