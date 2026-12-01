from pathlib import Path
import pytest
import chematic


def test_openbabel_fps_document_edit_roundtrip():
    fixture = Path(__file__).resolve().parents[2] / "chematic-fp" / "tests" / "data" / "openbabel-fp2.fps"
    doc = chematic.parse_fps_document(fixture.read_text(encoding="utf-8"))
    assert doc["header"]["num_bits"] == 1021
    assert [r["id"] for r in doc["records"]] == ["ethanol", "ethane"]
    doc["records"][0]["id"] = "edited"
    assert chematic.parse_fps_document(chematic.write_fps_document(doc)) == doc
    with pytest.raises(ValueError):
        chematic.parse_fps_document("#num_bits=9\n00fe\tx\n")
    doc["records"][0]["hex"] = "00"
    with pytest.raises(ValueError):
        chematic.write_fps_document(doc)
