import hashlib

import pytest

import chematic
from chematic.mapped_snapshot import MappedSnapshot


def core_snapshot(index, path):
    envelope = path.with_suffix(".envelope")
    index.save_snapshot(envelope)
    data = envelope.read_bytes()
    assert data[:8] == b"CHPYIDX1"
    pos = 16 + int.from_bytes(data[8:16], "little")
    length = int.from_bytes(data[pos:pos + 8], "little")
    raw = data[pos + 8:pos + 8 + length]
    path.write_bytes(raw)
    return raw[9:9 + raw[8]].decode()


@pytest.mark.parametrize("sorted_index", [False, True])
def test_mapping_agrees_with_real_index_and_survives_source_changes(tmp_path, sorted_index):
    rows = ["CCO", "C", "CC", "O", "CCO", "c1ccccc1"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp="ecfp4", population_sorted=sorted_index
    )
    path = tmp_path / "core.idx"
    version = core_snapshot(index, path)
    with MappedSnapshot(path, version=version, profile=0, max_entries=len(rows)) as mapped:
        assert mapped.count == len(rows)
        path.write_bytes(b"truncated after opening")
        for smiles in ["C", "CCO", "N"]:
            query = chematic.from_smiles(smiles).ecfp4()
            for threshold in [0.0, 0.7, 1.0]:
                expected = index.search_threshold(smiles, threshold, k=len(rows))
                result = mapped.search(query, threshold=threshold, limit=len(rows))
                assert [x[0] for x in result] == [x[0] for x in expected]
                assert [x[1] for x in result] == pytest.approx([x[1] for x in expected])
                assert mapped.search(query, threshold=threshold, limit=1) == result[:1]
        assert mapped.search(bytes(256), limit=0) == []
    with pytest.raises(ValueError, match="closed"):
        mapped.search(bytes(256))


def test_snapshot_rejects_damage_and_untrusted_headers(tmp_path):
    index = chematic.PreparedFingerprintIndex.from_smiles(["C", "O"], fp="ecfp4")
    path = tmp_path / "core.idx"
    version = core_snapshot(index, path)
    data = path.read_bytes()
    for bad in [data[:-1], data + b"x", data[:-33] + bytes([data[-33] ^ 1]) + data[-32:]]:
        path.write_bytes(bad)
        with pytest.raises(ValueError):
            MappedSnapshot(path, version=version, profile=0, max_entries=2)
    # A valid checksum does not make an invalid declared count acceptable.
    forged = bytearray(data[:-32])
    pos = 9 + forged[8] + 1
    forged[pos:pos + 8] = (100).to_bytes(8, "little")
    path.write_bytes(forged + hashlib.sha256(forged).digest())
    with pytest.raises(ValueError, match="count"):
        MappedSnapshot(path, version=version, profile=0, max_entries=100)
    path.write_bytes(data)
    for opts in [dict(version="wrong", profile=0, max_entries=2),
                 dict(version=version, profile=1, max_entries=2),
                 dict(version=version, profile=0, max_entries=1)]:
        with pytest.raises(ValueError):
            MappedSnapshot(path, **opts)


def test_zero_fingerprints_and_invalid_queries(tmp_path):
    version = b"test"
    content = b"CHFPIDX1" + bytes([len(version)]) + version + bytes([0])
    content += (2).to_bytes(8, "little") + bytes(512)
    path = tmp_path / "zeros.idx"
    path.write_bytes(content + hashlib.sha256(content).digest())
    with MappedSnapshot(path, version="test", profile=0, max_entries=2) as mapped:
        assert mapped.search(bytes(256), threshold=1, limit=2) == [(0, 1.0), (1, 1.0)]
        for query, threshold, limit in [(b"x", 0, 1), (bytes(256), float("nan"), 1),
                                        (bytes(256), 0, -1)]:
            with pytest.raises(ValueError):
                mapped.search(query, threshold=threshold, limit=limit)
