import chematic
import json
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


def test_mdff_skew_cell_and_companion_roundtrip():
    from pathlib import Path

    path = Path(__file__).parents[2] / "chematic-mol/tests/data/mdff-chematic-skew-fractional.posff"
    source = path.read_text(encoding="utf-8")
    ions = "! Si O\nmass = 28.085d0 15.999d0\nqch = 1d0 -0.5d0\n"
    record = chematic.parse_mdff_with_ions(source, ions)
    assert record["cell"] == [[4.1, 0, 0], [1.2, 5.3, 0], [0.4, 0.8, 6.7]]
    assert record["types"] == [14, 8]
    assert [atom["type_index"] for atom in record["atoms"]] == [0, 1, 1]
    text, companion = chematic.write_mdff_with_ions(record)
    assert chematic.parse_mdff_with_ions(text, companion) == record


def test_mdff_labeled_roundtrip_keeps_extra_columns():
    source = "1\nexample\n1 0 0\n0 1 0\n0 0 1\n1\nA\n1\nCartesian\nA 1 2 3 4 5 6 7 8 9\n"
    ions = "! A\nmass = 1.5d0\nqch = -0.2d0\n"
    record = chematic.parse_mdff_labeled_with_ions(source, ions)
    assert record["types"] == ["A"]
    assert record["atoms"][0]["extra_values"] == [4, 5, 6, 7, 8, 9]
    text, companion = chematic.write_mdff_labeled_with_ions(record)
    assert chematic.parse_mdff_labeled_with_ions(text, companion) == record
    with pytest.raises(ValueError):
        chematic.parse_mdff(source)
    with pytest.raises(ValueError):
        chematic.parse_mdff_labeled_with_ions(source.replace("7 8 9", "7 8"))


def test_cml_reaction_graph():
    text = '<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(text)
    assert chematic.write_cml_reaction(doc).startswith('<?xml')


def test_cml_reaction_rejects_duplicate_molecule_ids():
    source = ('<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule>'
              '<molecule id="m1"><atomArray><atom id="a2" elementType="O"/></atomArray></molecule></moleculeList>'
              '<reaction><reactantList><reactant><molecule ref="m1"/></reactant></reactantList></reaction></cml>')
    for parse in (chematic.parse_cml_reaction, chematic.parse_cml_reaction_geometry):
        with pytest.raises(ValueError, match="duplicate molecule id"):
            parse(source)


def test_cml_reaction_requires_element_and_two_bond_refs():
    source = ('<reaction><reactantList><reactant><molecule><atomArray>'
              '<atom id="a1" elementType="C"/><atom id="a2" elementType="O"/>'
              '<atom id="a3" elementType="N"/></atomArray><bondArray>'
              '<bond atomRefs2="a1 a2"/></bondArray></molecule></reactant></reactantList></reaction>')
    for invalid in (source.replace(' elementType="C"', ''), source.replace('a1 a2"', 'a1 a2 a3"')):
        for parse in (chematic.parse_cml_reaction, chematic.parse_cml_reaction_geometry):
            with pytest.raises(ValueError):
                parse(invalid)


def test_cml_reaction_rxn_roundtrip_explicit_origin_normalization():
    source = ('<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/>'
              '</atomArray></molecule></reactant></reactantList><productList><product><molecule>'
              '<atomArray><atom id="b1" elementType="O"/></atomArray></molecule></product></productList></reaction>')
    original = chematic.parse_cml_reaction(source)
    rich = json.loads(json.dumps(original))
    rich["steps"][0]["conditions"] = [{"key": "temperature", "value": "300 K"}]
    with pytest.raises(ValueError):
        chematic.to_rxn_document_json(json.dumps(rich))
    rxn = chematic.to_rxn_document_json(json.dumps(original))
    document = json.loads(chematic.from_rxn_document_json(rxn))
    with pytest.raises(ValueError):
        chematic.write_cml_reaction(document)
    document["steps"][0]["origin"] = "authored"
    for component in document["steps"][0]["components"]:
        component["origin"] = "authored"
    result = chematic.parse_cml_reaction(chematic.write_cml_reaction(document))
    components = result["steps"][0]["components"]
    assert [(c["role"], c["smiles"]) for c in components] == [
        ("reactant", "[CH4]"), ("product", "[OH2]")]


def test_cml_reaction_graph_roundtrip():
    source = '<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(source)
    assert chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))["steps"][0]["components"][0]["smiles"] == "[CH4]"
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source.replace('elementType="C"', 'elementType="C" x2="1" y2="2"'))


def test_jaguar_input_sections():
    input = {"charge": 0, "multiplicity": 1, "atoms": [
        {"atomic_number": 8, "position": [0, 0, 0]},
        {"atomic_number": 1, "position": [1, 0, 0]},
        {"atomic_number": 1, "position": [-0.24, 0.93, 0]},
    ]}
    assert chematic.parse_jaguar_input(chematic.write_jaguar_input(input)) == input


def test_jaguar_input():
    record = {"charge": 0, "multiplicity": 1, "atoms": [
        {"atomic_number": 8, "position": [0, 0, 0]},
        {"atomic_number": 1, "position": [1, 0, 0]},
        {"atomic_number": 1, "position": [-0.24, 0.93, 0]},
    ]}
    text = chematic.write_jaguar_input(record)
    assert chematic.parse_jaguar_input(text) == record


def test_jaguar_title_roundtrip():
    source = "water\n\n&gen\n&\n&zmat\nO1 0 0 0\nH2 0.96 0 0\nH3 -0.24 0.93 0\n&\n"
    record = chematic.parse_jaguar_input(source)
    assert record["title"] == "water"
    assert chematic.parse_jaguar_input(chematic.write_jaguar_input(record)) == record


def test_jaguar_noncanonical_labels():
    text = "water\n&gen\n&\n&zmat\nO9 0 0 0\nH7 0.96 0 0\nH4 -0.24 0.93 0\n&\n"
    record = chematic.parse_jaguar_input(text)
    assert record["atom_labels"] == ["O9", "H7", "H4"]
    assert chematic.parse_jaguar_input(chematic.write_jaguar_input(record)) == record
    record["atom_labels"][1] = "O7"
    with pytest.raises(ValueError):
        chematic.write_jaguar_input(record)


def test_mdff_fortran_cell_and_direct_coordinates():
    text = "1\ntest\n1D1 0 0\n0 1d1 0\n0 0 1D1\n1\nH\n1\nDirect\nH 0.2 0.3 0.4\n"
    record = chematic.parse_mdff(text)
    assert record["cell"] == [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]
    assert record["fractional"] is True
    assert record["atoms"][0]["position"] == [0.2, 0.3, 0.4]
    assert chematic.parse_mdff(chematic.write_mdff(record)) == record


def test_jaguar_uppercase_element_label():
    source = "chlorine\n&gen\nmultip=2\n&\n&zmat\nCL1 0 0 0\n&\n"
    record = chematic.parse_jaguar_input(source)
    assert record["atoms"][0]["atomic_number"] == 17
    assert record["atom_labels"] == ["CL1"]
    assert chematic.parse_jaguar_input(chematic.write_jaguar_input(record)) == record
    with pytest.raises(ValueError):
        chematic.parse_jaguar_input(source.replace("CL1", "Cfoo1"))


def test_cml_reaction_standalone_root():
    source = '<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>'
    doc = chematic.parse_cml_reaction(source)
    assert len(doc["steps"][0]["components"]) == 1
    assert chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))["steps"][0]["components"][0]["smiles"] == "[CH4]"


def test_cml_reaction_integer_stoichiometry():
    source = '<reaction><reactantList><reactant count="2.0"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><productList><product count="3"><molecule><atomArray><atom id="a2" elementType="O"/></atomArray></molecule></product></productList></reaction>'
    doc = chematic.parse_cml_reaction(source)
    assert [component["coefficient"] for component in doc["steps"][0]["components"]] == [2, 3]
    reread = chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))
    assert [component["coefficient"] for component in reread["steps"][0]["components"]] == [2, 3]
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source.replace('count="2.0"', 'count="0.5"'))


def test_cml_reaction_scientific_count_is_exact():
    source = '<reaction><reactantList><reactant count="0.2e1"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>'
    record = chematic.parse_cml_reaction(source)
    assert record["steps"][0]["components"][0]["coefficient"] == 2
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source.replace("0.2e1", "2.0000000000000001"))


def test_mdff_open_babel_ions_companion():
    source = "3\nwater\n0 0 0\n0 0 0\n0 0 0\n2\nO H\n1 2\nCartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
    ions = " ! O  H  \n mass = 15.9994d0 1.00794d0 \n ! O  H  \n qch = 0d0 0d0 \n"
    record = chematic.parse_mdff_with_ions(source, ions)
    assert record["masses"] == [15.9994, 1.00794]
    assert record["charges"] == [0.0, 0.0]
    text, companion = chematic.write_mdff_with_ions(record)
    assert chematic.parse_mdff_with_ions(text, companion) == record


def test_cml_reaction_direct_component_reference():
    source = '<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant ref="m1" count="2"/></reactantList></reaction></reactionList></cml>'
    doc = chematic.parse_cml_reaction(source)
    assert doc["steps"][0]["components"][0]["coefficient"] == 2
    assert chematic.parse_cml_reaction(chematic.write_cml_reaction(doc))["steps"][0]["components"][0]["coefficient"] == 2
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source.replace('ref="m1" count="2"', 'ref="missing" count="2"'))


def test_cml_reaction_geometry_preserves_coordinates():
    source = '<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C" x2="1" y2="2" x3="3" y3="4" z3="5"/></atomArray></molecule></reactant></reactantList></reaction>'
    record = chematic.parse_cml_reaction_geometry(source)
    assert record['geometries'][0] == {'component_id': 'reactant-1', 'coordinates_2d': [[1.0, 2.0]], 'coordinates_3d': [[3.0, 4.0, 5.0]]}
    written = chematic.write_cml_reaction_geometry(record)
    assert chematic.parse_cml_reaction_geometry(written)['geometries'] == record['geometries']
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction_geometry(source.replace(' z3="5"', ''))
    record['geometries'][0]['coordinates_3d'].append([1, 2, 3])
    with pytest.raises(ValueError):
        chematic.write_cml_reaction_geometry(record)


def test_cml_reaction_geometry_openbabel_molecule_fixtures():
    from pathlib import Path
    data = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "data"
    for cid in (702, 2519):
        cml = (data / f"cml-reaction-openbabel-cid{cid}.xml").read_text(encoding="utf-8")
        source = chematic.parse_pubchem_json((data / f"pubchem-cid{cid}-3d.json").read_text(encoding="utf-8"))[0]
        record = chematic.parse_cml_reaction_geometry(cml)
        assert sorted(record["geometries"][0]["coordinates_3d"]) == sorted(source["conformers"][0]["positions"])
        reread = chematic.parse_cml_reaction_geometry(chematic.write_cml_reaction_geometry(record))
        assert reread["geometries"] == record["geometries"]


def test_cml_reaction_direct_molecules_and_mechanism():
    source = '<mechanism><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C" x3="1" y3="2" z3="3"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><molecule ref="m1"/></reactantList><productList><molecule ref="m1"/></productList></reaction></reactionList></mechanism>'
    record = chematic.parse_cml_reaction_geometry(source)
    assert len(record["reaction"]["steps"][0]["components"]) == 2
    assert [g["coordinates_3d"] for g in record["geometries"]] == [[[1, 2, 3]], [[1, 2, 3]]]
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction_geometry(source.replace('ref="m1"', 'ref="missing"', 1))


def test_cml_reaction_document_id_and_title():
    source = '<reaction id="r-42" title="a &amp; b&#10;next"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList></reaction>'
    doc = chematic.parse_cml_reaction_geometry(source)
    assert doc["reaction_id"] == "r-42"
    assert doc["reaction_title"] == "a & b\nnext"
    reread = chematic.parse_cml_reaction_geometry(chematic.write_cml_reaction_geometry(doc))
    assert reread["reaction_id"] == doc["reaction_id"]
    assert reread["reaction_title"] == doc["reaction_title"]
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source)
    doc["reaction_title"] = "invalid\x01"
    with pytest.raises(ValueError):
        chematic.write_cml_reaction_geometry(doc)


def test_cml_reaction_document_conditions():
    source = '<reaction><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature">25 &amp; 30 °C</scalar></conditionList></reaction>'
    doc = chematic.parse_cml_reaction_geometry(source)
    assert doc["reaction"]["steps"][0]["conditions"] == [{"key": "temperature", "value": "25 & 30 °C"}]
    out = chematic.write_cml_reaction_geometry(doc)
    assert chematic.parse_cml_reaction_geometry(out)["reaction"]["steps"][0]["conditions"] == doc["reaction"]["steps"][0]["conditions"]
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction_geometry(source.replace('title="temperature"', 'title="temperature" units="K"'))
    with pytest.raises(ValueError):
        chematic.write_cml_reaction(doc["reaction"])


def test_cml_reaction_document_qualified_conditions():
    source = '<reaction xmlns:u="urn:units" xmlns:d="urn:conditions" xmlns:t="http://www.w3.org/2001/XMLSchema"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar dictRef="d:temperature" units="u:kelvin" dataType="t:double">298.15</scalar></conditionList></reaction>'
    doc = chematic.parse_cml_reaction_geometry(source)
    assert doc["reaction"]["steps"][0]["conditions"][0]["key"] == "{urn:conditions}temperature"
    assert doc["condition_metadata"][0]["units"] == {"namespace_uri": "urn:units", "local_name": "kelvin"}
    again = chematic.parse_cml_reaction_geometry(chematic.write_cml_reaction_geometry(doc))
    assert again["condition_metadata"] == doc["condition_metadata"]
    assert again["reaction"]["steps"][0]["conditions"] == doc["reaction"]["steps"][0]["conditions"]
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction_geometry(source.replace("u:kelvin", "missing:kelvin"))


def test_mdff_unlabeled_companion_uses_declared_type_order():
    source = "3\nwater\n0 0 0\n0 0 0\n0 0 0\n2\nO H\n1 2\nCartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
    record = chematic.parse_mdff_with_ions(source, "qch = -0.8d0 0.4d0")
    assert record["types"] == [8, 1]
    assert record["charges"] == [-0.8, 0.4]
    text, ions = chematic.write_mdff_with_ions(record)
    assert chematic.parse_mdff_with_ions(text, ions) == record
    with pytest.raises(ValueError):
        chematic.parse_mdff_with_ions(source, "qch = -0.8d0")


def test_cml_reaction_indigo_direct_layout():
    from pathlib import Path
    data = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "data"
    source = (data / "cml-reaction-indigo-ethanol.xml").read_text(encoding="utf-8")
    doc = chematic.parse_cml_reaction(source)
    output = chematic.write_cml_reaction_direct(doc)
    assert "<reactionList>" not in output
    assert len(chematic.parse_cml_reaction(output)["steps"][0]["components"]) == 3
    doc["steps"][0]["components"][0]["coefficient"] = 2
    with pytest.raises(ValueError):
        chematic.write_cml_reaction_direct(doc)


def test_cml_reaction_indigo_spectator():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/cml-reaction-indigo-agent.xml').read_text(encoding="utf-8")
    doc = chematic.parse_cml_reaction_geometry(source)
    assert doc['spectator_component_ids'] == ['agent-1']
    result = chematic.parse_cml_reaction_geometry(chematic.write_cml_reaction_geometry(doc))
    assert result['spectator_component_ids'] == ['agent-1']
    with pytest.raises(ValueError):
        chematic.parse_cml_reaction(source)


def test_cml_reaction_indigo_direct_spectator():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/cml-reaction-indigo-agent.xml').read_text(encoding="utf-8")
    doc = chematic.parse_cml_reaction_geometry(source)
    output = chematic.write_cml_reaction_geometry_direct(doc)
    assert chematic.parse_cml_reaction_geometry(output)['spectator_component_ids'] == ['agent-1']
    doc['spectator_component_ids'] = []
    with pytest.raises(ValueError):
        chematic.write_cml_reaction_geometry_direct(doc)


def test_pqs_openbabel_water():
    from pathlib import Path
    text = (Path(__file__).parents[2] / 'chematic-mol/tests/data/pqs-openbabel-water.pqs').read_text(encoding="utf-8")
    doc = chematic.parse_pqs(text)
    assert [a['atomic_number'] for a in doc['atoms']] == [8, 1, 1]
    assert chematic.parse_pqs(chematic.write_pqs(doc)) == doc
    with pytest.raises(ValueError):
        chematic.parse_pqs(text.replace('GEOM=PQS', 'GEOM=PQS BOHR'))


def test_dalton_openbabel_basis_modes():
    from pathlib import Path
    root = Path(__file__).parents[2] / 'chematic-mol/tests/data'
    for suffix, angstrom in [('', True), ('-atomic', False)]:
        doc = chematic.parse_dalton_input((root / f'dalton-openbabel-ethanol{suffix}.mol').read_text(encoding="utf-8"))
        assert doc['angstrom'] == angstrom
        assert sum(len(group['atoms']) for group in doc['atom_types']) == 9
        assert chematic.parse_dalton_input(chematic.write_dalton_input(doc)) == doc
        doc['atom_types'][0]['atoms'][0]['position'][0] = float('nan')
        with pytest.raises(ValueError):
            chematic.write_dalton_input(doc)


def test_crk_openbabel_2d_and_3d():
    from pathlib import Path
    root = Path(__file__).parents[2] / 'chematic-mol/tests/data'
    for dim in ('2d', '3d'):
        doc = chematic.parse_crk((root / f'crk-openbabel-ethanol-{dim}.xml').read_text(encoding="utf-8"))
        assert doc['is_3d'] == (dim == '3d')
        assert len(doc['atoms']) == 9 and len(doc['bonds']) == 8
        assert chematic.parse_crk(chematic.write_crk(doc)) == doc


def test_ball_stick_openbabel_ethanol():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/ball-stick-openbabel-ethanol.bs').read_text(encoding="utf-8")
    doc = chematic.parse_ball_stick(source)
    assert len(doc['atoms']) == 9 and doc['atoms'][0]['neighbors'] == [2, 9]
    assert chematic.parse_ball_stick(chematic.write_ball_stick(doc)) == doc
    doc['atoms'][0]['neighbors'] = [0]
    with pytest.raises(ValueError):
        chematic.write_ball_stick(doc)


def test_cacao_openbabel_ethanol():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/cacao-openbabel-ethanol.caccrt').read_text(encoding="utf-8")
    doc = chematic.parse_cacao(source)
    assert len(doc['atoms']) == 9 and doc['cell'] == [1, 1, 1, 90, 90, 90]
    assert chematic.parse_cacao(chematic.write_cacao(doc)) == doc
    with pytest.raises(ValueError):
        chematic.parse_cacao(source.replace('DIST', 'FRACTIONAL'))


def test_macromodel_openbabel_ethanol():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/macromodel-openbabel-ethanol.mmd').read_text(encoding="utf-8")
    doc = chematic.parse_macromodel(source)
    assert len(doc['atoms']) == 9 and doc['atoms'][0]['atom_type'] == 16
    assert chematic.parse_macromodel(chematic.write_macromodel(doc)) == doc
    doc['atoms'][0]['connections'][0]['atom'] = 10
    with pytest.raises(ValueError):
        chematic.write_macromodel(doc)


def test_pcmodel_openbabel_ethanol():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/pcmodel-openbabel-ethanol.pcm').read_text(encoding="utf-8")
    doc = chematic.parse_pcmodel(source)
    assert len(doc['atoms']) == 9 and doc['atoms'][0]['atom_type'] == 6
    assert chematic.parse_pcmodel(chematic.write_pcmodel(doc)) == doc
    doc['atoms'][0]['bonds'][0]['atom'] = 99
    with pytest.raises(ValueError):
        chematic.write_pcmodel(doc)


def test_feat_openbabel_ethanol():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/feat-openbabel-ethanol.feat').read_text(encoding="utf-8")
    doc = chematic.parse_feat(source)
    assert len(doc['atoms']) == 9 and doc['title'] == '702'
    assert chematic.parse_feat(chematic.write_feat(doc)) == doc
    with pytest.raises(ValueError):
        chematic.parse_feat(source + source)


def test_pubchem_xml_structure():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/pubchem-cid223-2d.xml').read_text(encoding="utf-8")
    doc = chematic.parse_pubchem_xml(source)
    assert doc['source_xml'] == source
    assert doc['compounds'][0]['cid'] == 223
    assert doc['compounds'][0]['atoms'][0]['charge'] == 1
    assert doc['compounds'][0]['conformers'][0]['two_d'] is True


def test_pubchem_xml_coordinate_edit():
    from pathlib import Path
    source = (Path(__file__).parents[2] / 'chematic-mol/tests/data/pubchem-cid702-3d.xml').read_text(encoding="utf-8")
    doc = chematic.parse_pubchem_xml(source)
    assert chematic.write_pubchem_xml(doc) == source
    doc['compounds'][0]['conformers'][0]['positions'][0][0] = 12.25
    output = chematic.write_pubchem_xml(doc)
    assert chematic.parse_pubchem_xml(output)['compounds'] == doc['compounds']
    doc['compounds'][0]['atoms'][0]['atomic_number'] = 6
    with pytest.raises(ValueError):
        chematic.write_pubchem_xml(doc)
    doc['compounds'][0]['atoms'][0]['atomic_number'] = 8
    doc['compounds'][0]['atoms'][0]['unknown_field'] = 1
    with pytest.raises(ValueError):
        chematic.write_pubchem_xml(doc)
