import pytest
import chematic
import json
from pathlib import Path


def test_qchem_input_writer_preserves_geometry_and_rem():
    record = {
        "charge": 0,
        "multiplicity": 1,
        "atoms": [
            {"atomic_number": 8, "position": [0.0, 0.0, 0.0]},
            {"atomic_number": 1, "position": [0.96, 0.0, 0.0]},
            {"atomic_number": 1, "position": [-0.24, 0.93, 0.0]},
        ],
        "rem": ["method hf", "basis sto-3g"],
    }
    assert chematic.write_qchem_input(record) == (
        "$molecule\n0 1\n8 0 0 0\n1 0.96 0 0\n1 -0.24 0.93 0\n"
        "$end\n\n$rem\nmethod hf\nbasis sto-3g\n$end\n"
    )
    record["rem"] = ["INPUT_BOHR=TRUE"]
    with pytest.raises(ValueError):
        chematic.write_qchem_input(record)


def test_openbabel_adf_charge_and_spin():
    record = {"charge": -1, "multiplicity": 2,
              "atoms": [{"atomic_number": 6, "position": [0.0, 1.0, 2.0]}], "rem": []}
    result = chematic.write_openbabel_adf(record)
    assert "CHARGE -1 1" in result
    assert "C 0 1 2" in result
    record["rem"] = ["method hf"]
    with pytest.raises(ValueError):
        chematic.write_openbabel_adf(record)


def test_pubchem_json_coordinate_edit():
    text = '{"atoms":{"aid":[1],"element":[8]},"coords":[{"type":[1],"aid":[1],"conformers":[{"x":[1],"y":[2]}]}]}'
    records = chematic.parse_pubchem_json(text)
    records[0]["conformers"][0]["positions"][0] = [5.0, 6.0, 0.0]
    result = chematic.write_pubchem_json(records)
    assert '"x":[5.0]' in result


def test_pubchem_json_rejects_ambiguous_atom_references():
    atom = {"aid": [1], "element": [6]}
    for prop in [
        {"charge": [{"aid": 4294967297, "value": 1}]},
        {"isotope": [{"aid": 1, "value": 13}, {"aid": 1, "value": 14}]},
    ]:
        with pytest.raises(ValueError):
            chematic.parse_pubchem_json(json.dumps({"atoms": {**atom, **prop}}))
    duplicate = {"atoms": atom, "coords": [{"type": [1], "aid": [1, 1],
                 "conformers": [{"x": [0, 5], "y": [0, 0]}]}]}
    with pytest.raises(ValueError):
        chematic.parse_pubchem_json(json.dumps(duplicate))


def test_pubchem_json_two_conformers_preserve_stereo():
    path = Path(__file__).parents[2] / "chematic-mol/tests/data/pubchem-cid5950-2d.json"
    source = json.loads(path.read_text(encoding="utf-8"))
    compound = source["PC_Compounds"][0]
    assert compound["stereo"]
    conformers = compound["coords"][0]["conformers"]
    conformers.append(json.loads(json.dumps(conformers[0])))
    records = chematic.parse_pubchem_json(json.dumps(source))
    records[0]["conformers"][0]["positions"][0][0] += 0.25
    records[0]["conformers"][1]["positions"][0][1] -= 0.5
    output = chematic.write_pubchem_json(records)
    reread = chematic.parse_pubchem_json(output)
    assert reread[0]["conformers"] == records[0]["conformers"]
    assert json.loads(output)["PC_Compounds"][0]["stereo"] == compound["stereo"]


def test_adf_input_roundtrip():
    source = "TITLE water\nCHARGE 0 0\nNumber of atoms\n3\nATOMS Cartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\nEnd\nBasis\nEnd\nGeometry\nEnd\n"
    record = chematic.parse_adf_input(source)
    assert record["title"] == "water"
    assert record["atoms"][1]["position"] == [0.96, 0.0, 0.0]
    assert chematic.parse_adf_input(chematic.write_adf_input(record)) == record
    with pytest.raises(ValueError):
        chematic.parse_adf_input(source.replace("Basis\nEnd", "Basis\nNested\nEnd\nEnd"))


def test_adf_flat_basis_and_geometry_retained():
    source = "TITLE oxygen\nCHARGE 0 0\nNumber of atoms\n1\nATOMS Cartesian\nO 0 0 0\nEnd\nBasis\n Type TZP\n Core Small\nEnd\nGeometry\n Optim Deloc\nEnd\n"
    record = chematic.parse_adf_input(source)
    assert record["basis_lines"] == ["Type TZP", "Core Small"]
    assert record["geometry_lines"] == ["Optim Deloc"]
    assert chematic.parse_adf_input(chematic.write_adf_input(record)) == record


def test_molpro_geometry_xyz():
    atoms = [{"atomic_number": 8, "position": [0.0, 0.0, 0.0]}, {"atomic_number": 1, "position": [0.96, 0.0, 0.0]}]
    text = chematic.write_molpro_geometry(atoms)
    assert text == "geomtyp=xyz\nangstrom\ngeometry={\n2\nCartesian geometry\nO 0 0 0\nH 0.96 0 0\n}\n"
    with pytest.raises(ValueError):
        chematic.write_molpro_geometry([{"atomic_number": 0, "position": [0, 0, 0]}])


def test_qchem_input_read_open_babel_template():
    text = "$comment\nwater\n$end\n$molecule\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93D0 0\n$end\n$rem\nmethod hf\n$end\n"
    record = chematic.parse_qchem_input(text)
    assert record["comment"] == ["water"]
    assert record["atoms"][2]["position"] == [-0.24, 0.93, 0.0]
    assert chematic.parse_qchem_input(chematic.write_qchem_input(record)) == record
    with pytest.raises(ValueError):
        chematic.parse_qchem_input(text.replace("method hf", "INPUT_BOHR true"))
    with pytest.raises(ValueError):
        chematic.write_openbabel_adf(record)


def test_qchem_input_comma_and_equals():
    text = "$molecule\n0,1\nO=0,0,0\nH,0.96,0,0\n$end\n$rem\nmethod,hf\n$end\n"
    record = chematic.parse_qchem_input(text)
    assert record["atoms"][1]["position"] == [0.96, 0.0, 0.0]
    assert chematic.parse_qchem_input(chematic.write_qchem_input(record)) == record


def test_qchem_symbol_case():
    text = "$molecule\n0 2\nCL 0 0 0\n$end\n$rem\nmethod hf\n$end\n"
    record = chematic.parse_qchem_input(text)
    assert record["atoms"][0]["atomic_number"] == 17
    assert chematic.parse_qchem_input(chematic.write_qchem_input(record)) == record


def test_qchem_input_explicit_angstrom_units():
    text = "$molecule\n0 1\nO 0 0 0\n$end\n$rem\nINPUT_BOHR = false\n$end\n"
    record = chematic.parse_qchem_input(text)
    assert chematic.parse_qchem_input(chematic.write_qchem_input(record)) == record
    with pytest.raises(ValueError):
        chematic.parse_qchem_input(text.replace("false", "true"))
