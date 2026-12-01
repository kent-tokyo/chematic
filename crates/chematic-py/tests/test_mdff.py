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
