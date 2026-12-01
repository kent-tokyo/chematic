import chematic
import pytest


def test_mdff_roundtrip():
    data = {"title": "water", "cell": [[10, 0, 0], [0, 10, 0], [0, 0, 10]],
            "types": [8, 1], "fractional": False,
            "atoms": [{"type_index": 0, "position": [0, 0, 0]},
                      {"type_index": 1, "position": [1, 0, 0]}]}
    text = chematic.write_mdff(data)
    assert chematic.parse_mdff(text) == data
    data["atoms"][0]["type_index"] = 2
    with pytest.raises(ValueError):
        chematic.write_mdff(data)


def test_cml_reaction_graph():
    text = '<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(text)
    assert chematic.write_cml_reaction(doc).startswith('<?xml')


def test_cml_reaction_graph_roundtrip():
    source = '<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(source)
    assert chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))["steps"][0]["components"][0]["smiles"] == "[CH4]"
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source.replace('elementType="C"', 'elementType="C" x2="1" y2="2"'))


def test_cml_reaction_graph_roundtrip():
    text = '<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(text)
    assert chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))["steps"][0]["components"][0]["smiles"] == "[CH4]"
