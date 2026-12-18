from chematic import elements


def test_element_lookup_and_missing_data():
    iron = elements.get('iron')
    assert iron.name == 'Iron'
    assert iron.symbol == 'Fe'
    assert (iron.atomic_number, iron.period, iron.group) == (26, 4, 8)
    assert iron.electron_configuration
    assert iron.electron_shells == (2, 8, 14, 2, 0, 0, 0)
    assert iron.outer_shell_electrons == 2
    assert iron.group_style_valence_electrons == 8
    assert elements.get('Lu').group_style_valence_electrons == 3
    assert elements.get('No').group_style_valence_electrons == 16
    assert elements.get('FE').symbol == 'Fe'
    assert elements.get('Og').electronegativity is None
    assert elements.get('nonsense') is None
