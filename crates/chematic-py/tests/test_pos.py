from pathlib import Path
import pytest
import chematic


def test_parse_pos_basis_and_primitive_vectors():
    source = (Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "data" / "pos-synthetic-crystal.pos").read_text(encoding="utf-8")
    record = chematic.parse_pos(source)
    assert record["title"] == "Synthetic example #221"
    assert record["primitive_vectors"][1] == [0.0, 4.0, 0.0]
    assert record["atoms"][1] == {"atomic_number": 8, "fractional": [0.25, 0.25, 0.25], "cartesian": [1.0, 1.0, 1.0]}
    assert record["source_text"] == source
    with pytest.raises(ValueError):
        chematic.parse_pos(source.replace("1.0 1.0 1.0", "NaN 1.0 1.0"))
