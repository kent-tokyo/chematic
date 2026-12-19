from chematic import elements
import pytest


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


def test_filtered_search():
    assert [e.symbol for e in elements.search(group=17, min_electronegativity=3.0)] == ['F', 'Cl']
    assert [e.symbol for e in elements.search(period=2, block='P')] == ['B', 'C', 'N', 'O', 'F', 'Ne']
    assert [e.symbol for e in elements.search(period=1, category='noble GAS')] == ['He']
    assert len(elements.search()) == 118
    assert elements.search(group=19) == []
    assert elements.search(min_electronegativity=float('nan')) == []
    with pytest.raises(ValueError, match='block'):
        elements.search(block='g')
    assert [e.symbol for e in elements.search(group=17, ranges={'melting_point_k': (170, 300)})] == ['Cl', 'Br']
    assert [e.symbol for e in elements.search(ranges={'electronegativity': (3.16, 3.16)})] == ['Cl']
    assert 'Og' not in [e.symbol for e in elements.search(ranges={'electronegativity': (None, None)})]
    assert elements.search(ranges={'melting_point_k': (400, 300)}) == []
    with pytest.raises(ValueError, match='property'):
        elements.search(ranges={'density': (None, None)})
