import json

import pytest

import chematic


def test_record_roundtrip_and_matching_similarity():
    mol = chematic.from_smiles("Cc1ccccc1C")
    other = chematic.from_smiles("Cc1cccc(C)c1")
    for version in (1, 2):
        a = chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=version)
        b = chematic.PharmacophoreFingerprintRecord.from_molecule(other, layout_version=version)
        assert a.generator_version == chematic.__version__
        record = json.loads(json.dumps(a.to_dict()))
        assert chematic.PharmacophoreFingerprintRecord.from_dict(record) == a
        assert a.bits == mol.pharmacophore_fp(version=version)
        assert a.tanimoto(b) == chematic.tanimoto(a.bits, b.bits)
    assert chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=1).bits == other.pharmacophore_fp(version=1)
    assert chematic.PharmacophoreFingerprintRecord.from_molecule(mol).bits != other.pharmacophore_fp()


def test_incompatible_records_refused_including_2d_vs_3d():
    mol = chematic.from_smiles("CCO")
    coords = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.2, 1.0, 0.0]]
    v1 = chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=1)
    v2 = chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=2)
    three = chematic.PharmacophoreFingerprintRecord.from_molecule(mol, coords=coords)
    assert three.bits == mol.pharmacophore_fp_3d(coords, version=2)
    assert three.tanimoto(three) == chematic.tanimoto(three.bits, three.bits)
    for a, b in ((v1, v2), (v2, three), (three, v1)):
        with pytest.raises(ValueError, match="dimensions and layout versions"):
            a.tanimoto(b)
    with pytest.raises(TypeError):
        v1.tanimoto(v1.bits)


def test_old_bytes_require_explicit_metadata_and_unknown_records_fail():
    cls = chematic.PharmacophoreFingerprintRecord
    raw = chematic.from_smiles("CCO").pharmacophore_fp(version=1)
    old = cls(raw, dimension="2d", layout_version=1)
    assert cls.from_dict(old.to_dict()) == old
    with pytest.raises(TypeError):
        cls(raw)
    with pytest.raises(ValueError):
        cls(b"short", "2d", 1)
    with pytest.raises(ValueError):
        cls(raw, "2d", True)
    with pytest.raises(ValueError):
        cls(raw, "4d", 1)
    with pytest.raises(ValueError):
        cls(raw, "2d", 1, generator_version="")
    with pytest.raises(ValueError):
        cls.from_molecule(chematic.from_smiles("CCO"), layout_version=True)
    for update in ({"schema_version": True}, {"schema_version": 2}, {"layout_version": 3},
                   {"format": "other"}, {"generator_version": 42}, {"bits_hex": "gg" * 256}, {"bits_hex": "00"},
                   {"extra": 1}):
        record = old.to_dict()
        record.update(update)
        with pytest.raises(ValueError):
            cls.from_dict(record)
    record = old.to_dict()
    del record["layout_version"]
    with pytest.raises(ValueError):
        cls.from_dict(record)
