import json

import chematic
import pytest
from chematic import rdkit_compat as Chem

_NAMES = [
    "ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path",
    "rdkit_ecfp4", "mhfp", "layered_fp", "erg",
]
_ALANINE = "C[C@H](N)C(=O)O"


@pytest.mark.parametrize("name", _NAMES)
def test_spec_matches_the_fingerprint(name):
    spec = chematic.fingerprint_spec(name)
    assert json.loads(json.dumps(spec)) == spec
    assert spec["bits_version"] == chematic.fingerprint_version(name)
    value = getattr(chematic.from_smiles(_ALANINE), spec["api"].removeprefix("Mol."))
    value = value() if callable(value) else value
    if spec["form"] == "minhash":
        assert len(value) == spec["n_bits"]
    elif spec["form"] == "layers":
        assert all(len(layer) * 8 == spec["n_bits"] for layer in value)
    elif name == "maccs":
        assert len(value) == (spec["n_bits"] + 7) // 8
    elif isinstance(value, bytes):
        assert len(value) * 8 == spec["n_bits"]
    else:
        assert len(value) == spec["n_bits"]


def test_compat_morgan_is_told_apart_from_native_ecfp4():
    native = chematic.fingerprint_spec("ecfp4")
    compat = chematic.fingerprint_spec("rdkit_morgan")
    assert native != compat
    assert compat["rdkit"] == "2026.09.3"
    assert native["rdkit"] is None


def test_every_morgan_setting_is_recorded_and_accepted_by_the_function():
    mol = Chem.MolFromSmiles(_ALANINE)
    seen = set()
    for radius in range(4):
        for n_bits in (128, 256, 512, 1024, 2048):
            for chirality in (False, True):
                spec = chematic.fingerprint_spec(
                    "rdkit_morgan", radius=radius, n_bits=n_bits, use_chirality=chirality
                )
                fp = Chem.rdMolDescriptors.GetMorganFingerprintAsBitVect(
                    mol, spec["radius"], nBits=spec["n_bits"],
                    useChirality=spec["use_chirality"],
                )
                assert fp.GetNumBits() == n_bits
                seen.add(json.dumps(spec, sort_keys=True))
    assert len(seen) == 40


@pytest.mark.parametrize(
    "name, settings",
    [
        ("nope", {}),
        ("ecfp4", {"radius": 3}),
        ("maccs", {"n_bits": 2048}),
        ("rdkit_morgan", {"radius": 4}),
        ("rdkit_morgan", {"n_bits": 1000}),
    ],
)
def test_unsupported_settings_raise(name, settings):
    with pytest.raises(ValueError):
        chematic.fingerprint_spec(name, **settings)
