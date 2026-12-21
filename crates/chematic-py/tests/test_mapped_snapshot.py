import hashlib

import pytest

import chematic
from chematic.mapped_snapshot import MappedSnapshot


def core_snapshot(index, path):
    envelope = path.with_suffix(".envelope")
    index.save_snapshot(envelope, portable=False)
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


@pytest.mark.parametrize("portable,dedup", [(False, False), (True, False), (True, True)])
@pytest.mark.parametrize("sorted_index", [False, True])
def test_python_snapshot_formats_with_rejected_rows(tmp_path, portable, dedup, sorted_index):
    rows = ["CCO", "invalid[[", "C", "CCO", "O", "c1ccccc1"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp="ecfp4", population_sorted=sorted_index
    )
    path = tmp_path / "python.idx"
    index.save_snapshot(path, portable=portable, deduplicate_smiles=dedup)
    # Portable compatibility depends on algorithm epoch, not producer version.
    version = "unrelated" if portable else chematic.__version__
    with MappedSnapshot(path, version=version, profile=0, max_entries=len(rows)) as mapped:
        for smiles in ["C", "CCO", "N"]:
            query = chematic.from_smiles(smiles).ecfp4()
            for threshold in (0.0, 0.5, 0.7, 1.0):
                expected = index.search_threshold(smiles, threshold, k=len(rows))
                got = mapped.search(query, threshold=threshold, limit=len(rows))
                assert [x[0] for x in got] == [x[0] for x in expected]
                assert [x[1] for x in got] == pytest.approx([x[1] for x in expected])
    with pytest.raises(ValueError):
        MappedSnapshot(path, version=version, profile=0, max_entries=len(index) - 1)
    with pytest.raises(ValueError):
        MappedSnapshot(path, version=version, profile=0, max_entries=len(rows), max_metadata_bytes=1)


def test_portable_dense_sparse_and_structural_corruption(tmp_path):
    version = b"1.3.9"
    header = b"CHFPIDX2" + bytes([len(version)]) + version + bytes([0])
    header += (0x00010309).to_bytes(4, "little") + (3).to_bytes(8, "little")
    # Empty, two bits and a fully populated dense fingerprint.
    records = b"\x01\x00" + b"\x01\x02\x00\x00\xff\x07" + b"\x00" + bytes([255]) * 256
    content = header + records
    path = tmp_path / "portable.idx"
    path.write_bytes(content + hashlib.sha256(content).digest())
    with MappedSnapshot(path, version="later", profile=0, max_entries=3) as mapped:
        query = bytes([1]) + bytes(255)
        assert mapped.search(query, threshold=0, limit=3) == [(1, 0.5), (2, 1 / 2048), (0, 0.0)]
    # A forged valid digest must not bypass sparse-order and epoch checks.
    for offset, replacement in [(len(header) + 4, b"\xff\x07\x00\x00"),
                                (9 + len(version) + 1, b"\x00\x00\x00\x00")]:
        forged = bytearray(content)
        forged[offset:offset + len(replacement)] = replacement
        path.write_bytes(forged + hashlib.sha256(forged).digest())
        with pytest.raises(ValueError):
            MappedSnapshot(path, version="later", profile=0, max_entries=3)


@pytest.mark.parametrize("dedup", [False, True])
def test_python_envelope_checks_smiles_and_mapping(tmp_path, dedup):
    import json

    index = chematic.PreparedFingerprintIndex.from_smiles(["C", "bad[[", "O"], fp="ecfp4")
    path = tmp_path / "python.idx"
    index.save_snapshot(path, portable=True, deduplicate_smiles=dedup)
    data = bytearray(path.read_bytes())
    data[-1] ^= 1
    path.write_bytes(data)
    with pytest.raises(ValueError, match="SMILES checksum"):
        MappedSnapshot(path, version="any", profile=0, max_entries=3)
    index.save_snapshot(path, portable=True, deduplicate_smiles=dedup)
    data = bytearray(path.read_bytes())
    meta_len = int.from_bytes(data[8:16], "little")
    meta = json.loads(data[16:16 + meta_len])
    meta["original_indices"] = [0, 0]
    edited = json.dumps(meta, separators=(",", ":")).encode()
    assert len(edited) == meta_len
    data[16:16 + meta_len] = edited
    size_pos = 16 + meta_len
    end = size_pos + 8 + int.from_bytes(data[size_pos:size_pos + 8], "little")
    data[end:end + 32] = hashlib.sha256(data[:end]).digest()
    path.write_bytes(data)
    with pytest.raises(ValueError, match="mapping"):
        MappedSnapshot(path, version="any", profile=0, max_entries=3)


def test_portable_reference_scan_matches_integer_bruteforce(tmp_path):
    import random

    rng = random.Random(8314)
    counts = [0, 1, 2, 126, 127, 128, 255, 2048] + [rng.randrange(300) for _ in range(90)]
    fingerprints = []
    records = bytearray()
    for count in counts:
        positions = sorted(rng.sample(range(2048), count))
        fp = sum(1 << bit for bit in positions)
        fingerprints.append(fp)
        if count <= 127:
            records.extend((1, count))
            for bit in positions:
                records.extend(bit.to_bytes(2, "little"))
        else:
            records.append(0)
            records.extend(fp.to_bytes(256, "little"))
    version = b"1.3.9"
    header = b"CHFPIDX2" + bytes([len(version)]) + version + bytes([0])
    header += (0x00010309).to_bytes(4, "little") + len(counts).to_bytes(8, "little")
    content = header + records
    path = tmp_path / "random.idx"
    path.write_bytes(content + hashlib.sha256(content).digest())
    with MappedSnapshot(path, version="different", profile=0, max_entries=len(counts)) as mapped:
        for query in [0, fingerprints[1], fingerprints[4], fingerprints[-1]]:
            scores = []
            for i, fp in enumerate(fingerprints):
                union = (query | fp).bit_count()
                scores.append((i, (query & fp).bit_count() / union if union else 1.0))
            for threshold in (0.0, 0.1, 0.5, 1.0):
                expected = sorted((x for x in scores if x[1] >= threshold),
                                  key=lambda x: (-x[1], x[0]))
                for limit in (1, 10, len(counts)):
                    assert mapped.search(query.to_bytes(256, "little"), threshold=threshold,
                                         limit=limit) == expected[:limit]


@pytest.mark.parametrize("portable", [False, True])
def test_native_scan_matches_across_chunk_boundaries_and_ties(tmp_path, portable):
    rows = ["C", "O", "CCO"] * 3000
    rows[4095] = "not a SMILES[["
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="ecfp4")
    path = tmp_path / "chunks.idx"
    index.save_snapshot(path, portable=portable)
    with MappedSnapshot(path, version=chematic.__version__, profile=0, max_entries=len(rows)) as mapped:
        for smiles in ["C", "CCO"]:
            query = chematic.from_smiles(smiles).ecfp4()
            for threshold in (0.0, 0.7, 1.0):
                for limit in (1, 10, 5000):
                    assert mapped.search(query, threshold=threshold, limit=limit) == (
                        index.search_threshold(smiles, threshold, k=limit))


def test_native_chunk_scanner_rejects_invalid_records():
    from chematic.chematic import _scan_mapped_chunk

    for records, count, portable in [
        (bytes(255), 1, False), (bytes(257), 1, False), (b"\x02", 1, True),
        (b"\x01\x02\x01\x00\x01\x00", 1, True),
    ]:
        with pytest.raises(ValueError):
            _scan_mapped_chunk(bytes(256), records, count, portable, 0.5, 10)


def test_native_chunk_index_validates_boundaries_and_absolute_offsets():
    from array import array
    from chematic.chematic import _index_mapped_chunk

    records = b"\x01\x00" + b"\x00" + bytes(256) + b"\x01\x01\xff\x07"
    packed, used = _index_mapped_chunk(records + b"next", 3, 1000)
    offsets = array("Q")
    offsets.frombytes(packed)
    assert list(offsets) == [1000, 1002, 1259]
    assert used == len(records)
    for raw, count in [(b"\x00" + bytes(255), 1), (b"\x01\x01\x00", 1),
                       (b"\x01\x02\x01\x00\x01\x00", 1), (b"\xff", 1),
                       (b"", 4097)]:
        with pytest.raises(ValueError):
            _index_mapped_chunk(raw, count, 0)


def test_native_split_metadata_rejects_malformed_fields_and_mapping():
    import json
    from array import array
    from chematic.chematic import _parse_mapped_metadata

    base = {"original_indices": [0, 2], "failed_indices": [1],
            "population_sorted": True, "smiles_bytes": 10, "smiles_digest": [0] * 32}
    packed, size, digest = _parse_mapped_metadata(json.dumps(base).encode(), 2)
    ids = array("Q")
    ids.frombytes(packed)
    assert (list(ids), size, digest) == ([0, 2], 10, bytes(32))
    for changes, limit in [
        ({"original_indices": [0, 0]}, 2), ({"failed_indices": [True]}, 2),
        ({"smiles_bytes": -1}, 2), ({"smiles_digest": [0] * 31}, 2),
        ({"unknown": 1}, 2), ({}, 1),
    ]:
        with pytest.raises(ValueError):
            _parse_mapped_metadata(json.dumps(base | changes).encode(), limit)
    duplicate = json.dumps(base).replace('"smiles_bytes": 10',
                                         '"smiles_bytes": 10, "smiles_bytes": 10')
    with pytest.raises(ValueError):
        _parse_mapped_metadata(duplicate.encode(), 2)


@pytest.mark.parametrize("force_wide", [False, True])
def test_portable_offsets_use_bounded_storage_and_select_wide_when_needed(tmp_path, monkeypatch, force_wide):
    from array import array
    import chematic.mapped_snapshot as mapped_module
    from chematic.mapped_snapshot import _offset_type

    assert _offset_type(0x1_0000_0000) == "Q"
    assert _offset_type(0xFFFFFFFF) == ("I" if array("I").itemsize == 4 else "Q")
    if force_wide:
        monkeypatch.setattr(mapped_module, "_offset_type", lambda _: "Q")
    rows = ["C", "O", "CCO"] * 1400
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="ecfp4")
    path = tmp_path / "offset-width.idx"
    index.save_snapshot(path, portable=True)
    with MappedSnapshot(path, version=chematic.__version__, profile=0, max_entries=len(rows)) as mapped:
        if force_wide:
            assert mapped._offsets.itemsize == 8
        elif array("I").itemsize == 4:
            assert mapped._offsets.itemsize == 4
        assert len(mapped._offsets) == len(rows)
        query = chematic.from_smiles("CCO").ecfp4()
        assert mapped.search(query, threshold=0.7, limit=20) == index.search_threshold("CCO", 0.7, k=20)


def test_original_row_id_width_is_safe_and_mapping_survives_rejected_rows(tmp_path):
    from array import array
    from chematic.mapped_snapshot import _compact_ids

    small = _compact_ids([0, 2, 0xFFFFFFFF])
    assert list(small) == [0, 2, 0xFFFFFFFF]
    if array("I").itemsize == 4:
        assert small.itemsize == 4
    packed = array("Q", [0, 2, 0xFFFFFFFF]).tobytes()
    assert list(_compact_ids(memoryview(packed).cast("Q"))) == [0, 2, 0xFFFFFFFF]
    assert list(_compact_ids(memoryview(b"").cast("Q"))) == []
    wide = _compact_ids([0, 2, 0x100000000])
    assert wide.itemsize == 8
    assert list(wide) == [0, 2, 0x100000000]
    wide_packed = array("Q", wide).tobytes()
    wide_view = _compact_ids(memoryview(wide_packed).cast("Q"))
    assert wide_view.itemsize == 8
    assert list(wide_view) == list(wide)
    rows = ["CCO", "invalid[[", "O", "CCO"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="ecfp4")
    for portable in (False, True):
        path = tmp_path / f"ids-{portable}.idx"
        index.save_snapshot(path, portable=portable)
        with MappedSnapshot(path, version=chematic.__version__, profile=0, max_entries=len(rows)) as mapped:
            assert list(mapped._ids) == [0, 2, 3]
            if array("I").itemsize == 4:
                assert mapped._ids.itemsize == 4
            query = chematic.from_smiles("CCO").ecfp4()
            assert mapped.search(query, threshold=0, limit=4) == index.search_threshold("CCO", 0, k=4)
