"""Wildcards survive chematic's atom-record MolJSON routes."""
import json

import chematic
import pytest


@pytest.mark.parametrize("smiles", ["*C", "[13*H-]C", "C[*]N"])
def test_wildcard_roundtrip(smiles):
    source = chematic.from_smiles(smiles)
    encoded = source.to_moljson()
    assert "*" in [atom["element"] for atom in json.loads(encoded)["atoms"]]
    assert chematic.from_moljson(encoded).smiles == source.smiles
    assert chematic.convert_format(encoded, "moljson", "smiles") == source.smiles
