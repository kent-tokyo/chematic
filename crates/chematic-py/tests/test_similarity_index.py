"""Tests for SimilarityIndex (LSH-based approximate nearest neighbor search)."""
import hashlib
import pathlib
import sys

import pytest
import chematic


SMILES_LIST = [
    "c1ccccc1",            # benzene
    "Cc1ccccc1",           # toluene
    "Clc1ccccc1",          # chlorobenzene
    "Oc1ccccc1",           # phenol
    "CCO",                  # ethanol
    "CCCO",                 # propanol
    "CC(=O)O",              # acetic acid
]


@pytest.fixture(scope="module")
def index():
    idx = chematic.SimilarityIndex()
    for smi in SMILES_LIST:
        idx.add(smi)
    return idx


def test_from_smiles_constructor():
    idx = chematic.SimilarityIndex.from_smiles(SMILES_LIST)
    assert idx is not None


def test_search_returns_results(index):
    results = index.search("c1ccccc1", threshold=0.3)
    assert isinstance(results, list)
    assert len(results) >= 1


def test_search_self_similar(index):
    # Benzene should find itself as most similar
    results = index.search("c1ccccc1", threshold=0.5)
    assert len(results) >= 1
    idx_found, sim = results[0]
    assert isinstance(idx_found, int)
    assert 0.0 <= sim <= 1.0
    assert sim >= 0.5


def test_search_with_k(index):
    results = index.search("c1ccccc1", threshold=0.0, k=3)
    assert len(results) <= 3


def test_get_smiles(index):
    smiles = index.get_smiles(0)
    assert isinstance(smiles, str)
    assert len(smiles) > 0


def test_get_smiles_out_of_bounds(index):
    # Consistent with add()/search()/from_smiles(), which all raise ValueError
    # on invalid input rather than returning a sentinel.
    with pytest.raises(ValueError):
        index.get_smiles(9999)


def test_add_and_search():
    idx = chematic.SimilarityIndex()
    idx.add("c1ccccc1")
    results = idx.search("c1ccccc1", threshold=0.0)
    assert len(results) == 1


def test_prepared_fingerprint_index_reuses_database():
    idx = chematic.PreparedFingerprintIndex.from_smiles(
        ["invalid", *SMILES_LIST], fp="ecfp4"
    )
    assert len(idx) == len(SMILES_LIST)
    results = idx.search("c1ccccc1", k=3)
    assert results[0][0] == 1  # original-list index after the invalid entry
    assert results[0][1] == pytest.approx(1.0)
    assert idx.get_smiles(0) == "c1ccccc1"


def test_prepared_fingerprint_index_supports_rdkit_compatible_profile():
    idx = chematic.PreparedFingerprintIndex.from_smiles(
        ["invalid", "c1ccccc1", "CC"], fp="rdkit_ecfp4"
    )
    assert idx.failed_indices() == [0]
    results = idx.search("c1ccccc1", k=2)
    assert results[0][0] == 1
    assert results[0][1] == pytest.approx(1.0)


def test_exact_top_k_keeps_disjoint_rdkit_morgan_rows():
    # RDKit 2026.09.1 Morgan radius=2, size=2048: C/C=1; C/N, C/O, C/CC=0.
    db = ["N", "C", "O", "CC"]
    expected = [(1, 1.0), (0, 0.0), (2, 0.0), (3, 0.0)]
    index = chematic.PreparedFingerprintIndex.from_smiles(db, fp="rdkit_ecfp4")
    assert index.search("C", k=4) == expected


def test_prepared_fingerprint_index_rejects_unknown_fp():
    with pytest.raises(ValueError, match="unknown fingerprint type"):
        chematic.PreparedFingerprintIndex.from_smiles(SMILES_LIST, fp="unknown")


@pytest.mark.parametrize(
    "fp", ["ecfp4", "rdkit_ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path"]
)
def test_population_sorted_index_preserves_results_and_original_ids(fp):
    import math

    # Repeated and disjoint fingerprints exercise equal-score ordering. The
    # invalid input exercises compact-to-original ID mapping.
    rows = [
        "invalid",
        *(["CC", "C", "c1ccccc1", "O", "CCO", "C", "F[C@H](Cl)Br", "F[C@@H](Cl)Br"] * 525),
    ]
    normal = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp=fp, population_sorted=False
    )
    # The population-sorted layout is the default.
    sorted_index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp=fp)
    assert len(sorted_index) == len(normal)
    assert sorted_index.failed_indices() == normal.failed_indices() == [0]
    assert sorted_index.get_smiles(0) == normal.get_smiles(0) == "CC"
    for i in [4, 1234, len(normal) - 1]:
        assert sorted_index.get_smiles(i) == normal.get_smiles(i)
    for query in ["C", "CCO", "c1ccccc1", "F[C@H](Cl)Br"]:
        for k in [0, 1, 10, 16, 17, len(normal) + 1]:
            assert sorted_index.search(query, k=k) == normal.search(query, k=k)
            for threshold in [0.0, 0.5, math.nextafter(0.5, 1.0), 0.9, 0.99, 1.0]:
                assert sorted_index.search_threshold(query, threshold, k=k) == (
                    normal.search_threshold(query, threshold, k=k)
                )
    for invalid in [-0.1, 1.1, float("nan")]:
        with pytest.raises(ValueError):
            sorted_index.search_threshold("C", invalid)


def test_population_sorted_empty_index():
    for population_sorted in (True, False):
        index = chematic.PreparedFingerprintIndex.from_smiles(
            [], population_sorted=population_sorted
        )
        assert len(index) == 0
        assert index.search("C") == []
        assert index.search_threshold("C", 1.0) == []

@pytest.mark.parametrize("sorted_index", [False, True])
def test_prepared_index_snapshot_roundtrip_and_limits(tmp_path, sorted_index):
    import os

    source = ["CCO", "invalid[[", "C", "c1ccccc1", "CCO"]
    index = chematic.PreparedFingerprintIndex.from_smiles(source, fp="rdkit_ecfp4", population_sorted=sorted_index)
    path = tmp_path / "fingerprints.cidx"
    index.save_snapshot(path, portable=False)
    restored = chematic.PreparedFingerprintIndex.load_snapshot(os.fsencode(path), max_entries=len(source))
    assert len(restored) == len(index)
    assert restored.failed_indices() == [1]
    assert [restored.get_smiles(i) for i in range(len(restored))] == [index.get_smiles(i) for i in range(len(index))]
    for threshold in [0.0, 0.7, 0.9, 1.0]:
        assert restored.search_threshold("CCO", threshold, k=len(source)) == index.search_threshold("CCO", threshold, k=len(source))
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=1)
    with pytest.raises(ValueError, match="metadata"):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=10, max_metadata_bytes=1)
    old = path.read_bytes()
    with pytest.raises(ValueError, match="metadata"):
        index.save_snapshot(path, portable=False, max_metadata_bytes=1)
    assert path.read_bytes() == old
    damaged = bytearray(old)
    damaged[-33] ^= 1
    path.write_bytes(damaged)
    with pytest.raises(ValueError, match="checksum"):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=10)


def test_prepared_index_snapshot_rejects_inconsistent_mapping(tmp_path):
    import hashlib
    import json
    import struct

    path = tmp_path / "bad-mapping.cidx"
    index = chematic.PreparedFingerprintIndex.from_smiles(["CC", "N"])
    index.save_snapshot(path, portable=False)
    data = path.read_bytes()
    meta_len = struct.unpack_from("<Q", data, 8)[0]
    meta = json.loads(data[16:16 + meta_len])
    meta["original_indices"] = [0, 0]
    new_meta = json.dumps(meta, separators=(",", ":")).encode()
    payload = data[:8] + struct.pack("<Q", len(new_meta)) + new_meta + data[16 + meta_len:-32]
    path.write_bytes(payload + hashlib.sha256(payload).digest())
    with pytest.raises(ValueError, match="mapping"):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=10)


def test_snapshot_io_allows_other_python_threads_to_run(tmp_path):
    import sys
    import threading
    import time

    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO"] * 40_000)
    path = tmp_path / "concurrent.cidx"
    stop = threading.Event()
    started = threading.Event()
    ticks = [0]

    def ticker():
        started.set()
        while not stop.is_set():
            ticks[0] += 1
            time.sleep(0.001)

    thread = threading.Thread(target=ticker)
    thread.start()
    assert started.wait(5)
    previous_interval = sys.getswitchinterval()
    sys.setswitchinterval(60.0)
    try:
        before = ticks[0]
        index.save_snapshot(path)
        assert ticks[0] > before, "other Python thread did not run during save"
        before = ticks[0]
        loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=40_000)
        assert ticks[0] > before, "other Python thread did not run during load"
        assert len(loaded) == len(index)
        before = ticks[0]
        eager = chematic.PreparedFingerprintIndex.load_snapshot(
            path, max_entries=40_000, verify_smiles=True
        )
        assert ticks[0] > before, "other Python thread did not run during verified load"
        assert len(eager) == len(index)
    finally:
        sys.setswitchinterval(previous_interval)
        stop.set()
        thread.join(timeout=5)


def test_population_screen_count_is_a_bounded_candidate_count():
    rows = ["C", "CC", "CCO", "invalid[[", "c1ccccc1", "CCO"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="rdkit_ecfp4")
    assert index.population_screen_count("CCO", 0.0) == len(index) == 5
    counts = [index.population_screen_count("CCO", t) for t in [0.0, 0.7, 0.9, 1.0]]
    assert counts == sorted(counts, reverse=True)
    for threshold, count in zip([0.0, 0.7, 0.9, 1.0], counts):
        assert len(index.search_threshold("CCO", threshold, k=len(rows))) <= count
    for threshold in [float("nan"), float("inf"), -0.1, 1.1]:
        with pytest.raises(ValueError):
            index.population_screen_count("CCO", threshold)
    with pytest.raises(ValueError):
        index.population_screen_count("invalid[[", 0.9)
    unsorted = chematic.PreparedFingerprintIndex.from_smiles(rows, population_sorted=False)
    with pytest.raises(ValueError, match="population_sorted"):
        unsorted.population_screen_count("CCO", 0.9)

@pytest.mark.parametrize("population_sorted", [False, True])
def test_portable_snapshot_preserves_mapping_and_search(tmp_path, population_sorted):
    rows = ["CCO", "invalid[[", "C", "c1ccccc1", "CCO"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp="rdkit_ecfp4", population_sorted=population_sorted
    )
    path = tmp_path / "portable.cidx"
    index.save_snapshot(path, portable=True)
    raw = path.read_bytes()
    assert b"CHFPIDX3" in raw
    restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    assert restored.failed_indices() == index.failed_indices()
    assert [restored.get_smiles(i) for i in range(len(restored))] == [index.get_smiles(i) for i in range(len(index))]
    for query in ["CCO", "C", "c1ccccc1"]:
        for threshold in [0.0, 0.7, 0.9, 1.0]:
            assert restored.search_threshold(query, threshold, k=10) == index.search_threshold(query, threshold, k=10)
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=1)
    raw = bytearray(raw)
    raw[-1] ^= 1
    path.write_bytes(raw)
    # The separately stored SMILES are verified at first access.
    damaged = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    assert damaged.search_threshold("CCO", 0.7, k=10) == index.search_threshold("CCO", 0.7, k=10)
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        damaged.get_smiles(0)


def test_portable_lazy_smiles_detect_modification_after_loading(tmp_path):
    rows = ["CCO", "C", "c1ccccc1"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "index.cidx"
    index.save_snapshot(path, portable=True)
    lazy = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=3)
    # Alter the SMILES region after loading but before first access.
    raw = bytearray(path.read_bytes())
    raw[-2] ^= 1
    path.write_bytes(raw)
    assert lazy.search("CCO") == index.search("CCO")
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        lazy.get_smiles(0)
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        lazy.save_snapshot(tmp_path / "copy.cidx", portable=True)


def test_portable_lazy_smiles_survive_atomic_path_replacement(tmp_path):
    rows = ["CCO", "C", "c1ccccc1"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "index.cidx"
    index.save_snapshot(path, portable=True)
    lazy = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=3)
    replacement = tmp_path / "replacement"
    replacement.write_bytes(b"different file")
    blocked = False
    try:
        replacement.replace(path)
    except PermissionError:
        if sys.platform != "win32":
            raise
        # MoveFileEx may refuse to replace an open destination on Windows.
        # In that case the original handle and path must remain usable.
        blocked = True
    assert [lazy.get_smiles(i) for i in range(3)] == rows
    out = tmp_path / "copy.cidx"
    lazy.save_snapshot(out, portable=True)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(out, max_entries=3)
    assert [loaded.get_smiles(i) for i in range(3)] == rows
    if blocked:
        del lazy
        replacement.replace(path)
        assert path.read_bytes() == b"different file"

@pytest.mark.parametrize("mutation", ["metadata", "fingerprint", "truncate", "append"])
def test_portable_snapshot_rejects_core_corruption(tmp_path, mutation):
    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO", "C"])
    path = tmp_path / "index.cidx"
    index.save_snapshot(path, portable=True)
    raw = bytearray(path.read_bytes())
    metadata_length = int.from_bytes(raw[8:16], "little")
    if mutation == "metadata":
        raw[16] ^= 1
    elif mutation == "fingerprint":
        raw[16 + metadata_length + 8] ^= 1
    elif mutation == "truncate":
        raw.pop()
    else:
        raw.append(0)
    path.write_bytes(raw)
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=2)


def test_portable_empty_snapshot_and_metadata_limit(tmp_path):
    index = chematic.PreparedFingerprintIndex.from_smiles([])
    path = tmp_path / "empty.cidx"
    index.save_snapshot(path, portable=True)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=0)
    assert len(loaded) == 0
    assert loaded.search("C") == []
    with pytest.raises(ValueError):
        loaded.get_smiles(0)
    with pytest.raises(ValueError):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=0, max_metadata_bytes=1)

@pytest.mark.parametrize("population_sorted", [False, True])
def test_migrate_legacy_snapshot_recomputes_and_preserves_python_metadata(tmp_path, population_sorted):
    import hashlib
    import struct

    rows = ["CCO", "invalid[[", "C", "c1ccccc1", "CCO"]
    source = tmp_path / "old.idx"
    target = tmp_path / "new.idx"
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="rdkit_ecfp4", population_sorted=population_sorted)
    index.save_snapshot(source, portable=False)
    # Emulate an older producer and recompute both the inner and outer checksums.
    data = bytearray(source.read_bytes())
    metadata_len = struct.unpack_from("<Q", data, 8)[0]
    length_at = 16 + metadata_len
    fp_len = struct.unpack_from("<Q", data, length_at)[0]
    start = length_at + 8
    assert data[start:start + 8] == b"CHFPIDX1"
    version_len = data[start + 8]
    data[start + 9:start + 9 + version_len] = b"X" * version_len
    inner_end = start + fp_len
    data[inner_end - 32:inner_end] = hashlib.sha256(data[start:inner_end - 32]).digest()
    data[-32:] = hashlib.sha256(data[:-32]).digest()
    source.write_bytes(data)
    producer = chematic.PreparedFingerprintIndex.migrate_legacy_snapshot(source, target, max_entries=len(rows))
    assert producer == "X" * version_len
    restored = chematic.PreparedFingerprintIndex.load_snapshot(target, max_entries=len(rows))
    assert restored.failed_indices() == [1]
    assert [restored.get_smiles(i) for i in range(len(restored))] == [index.get_smiles(i) for i in range(len(index))]
    for query in ["CCO", "C", "c1ccccc1"]:
        for threshold in [0.0, 0.7, 0.9, 1.0]:
            assert restored.search_threshold(query, threshold, k=10) == index.search_threshold(query, threshold, k=10)
    before = target.read_bytes()
    with pytest.raises((OSError, ValueError)):
        chematic.PreparedFingerprintIndex.migrate_legacy_snapshot(source, target, max_entries=len(rows))
    assert target.read_bytes() == before
    with pytest.raises((OSError, ValueError)):
        chematic.PreparedFingerprintIndex.migrate_legacy_snapshot(source, tmp_path / "too-small.idx", max_entries=1)
    assert not (tmp_path / "too-small.idx").exists()
    # Mutate one fingerprint while keeping both checksums internally consistent.
    fp_start = start + 9 + version_len + 1 + 8
    data[fp_start] ^= 1
    data[inner_end - 32:inner_end] = hashlib.sha256(data[start:inner_end - 32]).digest()
    data[-32:] = hashlib.sha256(data[:-32]).digest()
    source.write_bytes(data)
    bad_target = tmp_path / "bad.idx"
    with pytest.raises((OSError, ValueError), match="fingerprint differs"):
        chematic.PreparedFingerprintIndex.migrate_legacy_snapshot(source, bad_target, max_entries=len(rows))
    assert not bad_target.exists()

@pytest.mark.parametrize("profile", ["ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path", "rdkit_ecfp4"])
@pytest.mark.parametrize("portable", [False, True])
def test_snapshot_header_inspection_is_explicitly_unverified(tmp_path, profile, portable):
    index = chematic.PreparedFingerprintIndex.from_smiles(["C", "CCO", "invalid[["], fp=profile)
    path = tmp_path / "index.cidx"
    index.save_snapshot(path, portable=portable)
    header = chematic.PreparedFingerprintIndex.inspect_snapshot(path)
    assert header["envelope_version"] == (4 if portable else 1)
    assert header["fingerprint_format_version"] == (3 if portable else 1)
    assert header["fingerprint_profile"] == profile
    assert header["entries"] == 2
    assert header["version_compatible"] is True
    assert header["checksum_verified"] is False
    assert (header["algorithm_epoch"] is not None) == portable
    # Inspection makes no checksum claim, even if the remaining bytes are corrupt.
    raw = bytearray(path.read_bytes())
    raw[-1] ^= 1
    path.write_bytes(raw)
    assert chematic.PreparedFingerprintIndex.inspect_snapshot(path)["checksum_verified"] is False
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.inspect_snapshot(path, max_metadata_bytes=0)
    path.write_bytes(raw[:12])
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.inspect_snapshot(path)


def test_portable_save_limit_preserves_destination_and_resave_is_identical(tmp_path):
    rows = ["CCO", "invalid[[", "C/C=C/C", "c1ccccc1"] * 30
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="rdkit_ecfp4")
    path = tmp_path / "index.cidx"
    index.save_snapshot(path, portable=True)
    original = path.read_bytes()
    with pytest.raises(ValueError, match="max_metadata_bytes"):
        index.save_snapshot(path, portable=True, max_metadata_bytes=1)
    assert path.read_bytes() == original
    restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    copy = tmp_path / "copy.cidx"
    restored.save_snapshot(copy, portable=True)
    assert copy.read_bytes() == original

@pytest.mark.parametrize("population_sorted", [False, True])
def test_deduplicated_snapshot_roundtrip_and_lazy_integrity(tmp_path, population_sorted):
    rows = ["CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC", "C", "invalid[["] * 200
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, population_sorted=population_sorted)
    old, new = tmp_path / "portable", tmp_path / "dedup"
    index.save_snapshot(old, portable=True)
    index.save_snapshot(new, deduplicate_smiles=True)
    assert new.read_bytes()[:8] == b"CHPYIDX4"
    assert chematic.PreparedFingerprintIndex.inspect_snapshot(new)["envelope_version"] == 4
    assert new.stat().st_size < old.stat().st_size
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(new, max_entries=len(rows))
    assert loaded.failed_indices() == index.failed_indices()
    assert [loaded.get_smiles(i) for i in range(len(loaded))] == [index.get_smiles(i) for i in range(len(index))]
    assert loaded.search_threshold("C", 0.0, k=20) == index.search_threshold("C", 0.0, k=20)
    rewritten = tmp_path / "rewritten"
    loaded.save_snapshot(rewritten, portable=True, deduplicate_smiles=True)
    assert rewritten.read_bytes() == new.read_bytes()
    with pytest.raises(ValueError, match="requires portable"):
        index.save_snapshot(tmp_path / "invalid", portable=False, deduplicate_smiles=True)
    raw = bytearray(new.read_bytes())
    raw[-1] ^= 1
    new.write_bytes(raw)
    damaged = chematic.PreparedFingerprintIndex.load_snapshot(new, max_entries=len(rows))
    assert damaged.search("C", k=3) == index.search("C", k=3)
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        damaged.get_smiles(0)


@pytest.mark.parametrize("mutation", ["id", "count", "utf8", "truncate"])
def test_deduplicated_snapshot_rejects_forged_dictionary_ids(tmp_path, mutation):
    import hashlib
    import json
    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO", "C", "CCO"])
    path = tmp_path / "index"
    index.save_snapshot(path, portable=True, deduplicate_smiles=True)
    data = path.read_bytes()
    length = int.from_bytes(data[8:16], "little")
    meta = json.loads(data[16:16 + length])
    size_pos = 16 + length
    snapshot_size = int.from_bytes(data[size_pos:size_pos + 8], "little")
    snapshot = data[size_pos + 8:size_pos + 8 + snapshot_size]
    dictionary = bytearray(data[size_pos + 8 + snapshot_size + 32:])
    if mutation == "id":
        dictionary[-4:] = (0xffffffff).to_bytes(4, "little")
    elif mutation == "count":
        dictionary[:4] = (0xffffffff).to_bytes(4, "little")
    elif mutation == "utf8":
        dictionary[8] = 0xff
    else:
        dictionary.pop()
    meta["smiles_bytes"] = len(dictionary)
    meta["smiles_digest"] = list(hashlib.sha256(dictionary).digest())
    encoded = json.dumps(meta, separators=(",", ":")).encode()
    prefix = b"CHPYIDX4" + len(encoded).to_bytes(8, "little") + encoded + len(snapshot).to_bytes(8, "little") + snapshot
    path.write_bytes(prefix + hashlib.sha256(prefix).digest() + dictionary)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=3)
    with pytest.raises(ValueError):
        loaded.get_smiles(0)
    with pytest.raises(ValueError):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=3, verify_smiles=True)


def test_deduplicated_snapshot_enforces_expansion_limit(tmp_path):
    import json
    rows = ["C" * 80] * 100
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "index"
    index.save_snapshot(path, portable=True, deduplicate_smiles=True)
    data = path.read_bytes()
    length = int.from_bytes(data[8:16], "little")
    meta = json.loads(data[16:16 + length])
    limit = length + meta["smiles_bytes"]
    assert limit < sum(map(len, rows))
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows), max_metadata_bytes=limit)
    assert loaded.search("C", k=1)
    with pytest.raises(ValueError, match="expanded SMILES"):
        loaded.get_smiles(0)
    with pytest.raises(ValueError, match="expanded SMILES"):
        chematic.PreparedFingerprintIndex.load_snapshot(
            path, max_entries=len(rows), max_metadata_bytes=limit, verify_smiles=True
        )


def test_deduplicated_snapshot_empty_index(tmp_path):
    index = chematic.PreparedFingerprintIndex.from_smiles([])
    path = tmp_path / "empty"
    index.save_snapshot(path, portable=True, deduplicate_smiles=True)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=0)
    assert len(loaded) == 0
    assert loaded.search("C") == []
    copy = tmp_path / "copy"
    loaded.save_snapshot(copy, portable=True, deduplicate_smiles=True)
    assert copy.read_bytes() == path.read_bytes()


def test_deduplicated_random_access_and_resave_to_each_format(tmp_path):
    rows = ["CCO", "C", "c1ccccc1", "CCO", "N"] * 240
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "dedup"
    index.save_snapshot(path, portable=True, deduplicate_smiles=True)
    restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    for i in (len(rows) - 1, 0, 599, 600, 13):
        assert restored.get_smiles(i) == rows[i]
    with pytest.raises(ValueError, match="out of range"):
        restored.get_smiles(len(rows))
    for portable, dedup in ((False, False), (True, False), (True, True)):
        out = tmp_path / f"copy-{portable}-{dedup}"
        restored.save_snapshot(out, portable=portable, deduplicate_smiles=dedup)
        copy = chematic.PreparedFingerprintIndex.load_snapshot(out, max_entries=len(rows))
        assert [copy.get_smiles(i) for i in (0, 599, len(rows) - 1)] == [rows[0], rows[599], rows[-1]]
        assert copy.search_threshold("CCO", .7, k=20) == index.search_threshold("CCO", .7, k=20)


def test_deduplicated_lazy_resave_detects_source_changes_after_cached_read(tmp_path):
    rows = ["C", "CCO", "C", "invalid[["]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    source = tmp_path / "source"
    index.save_snapshot(source, portable=True, deduplicate_smiles=True)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    assert loaded.get_smiles(0) == "C"  # Cache a successfully verified dictionary.
    altered = bytearray(source.read_bytes())
    altered[-1] ^= 1
    source.write_bytes(altered)
    destination = tmp_path / "destination"
    destination.write_bytes(b"unchanged")
    with pytest.raises(ValueError, match="SMILES metadata"):
        loaded.save_snapshot(destination, portable=True, deduplicate_smiles=True)
    assert destination.read_bytes() == b"unchanged"


def test_deduplicated_lazy_resave_keeps_expanded_save_limit(tmp_path):
    import json

    rows = ["C" * 80] * 100
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    source = tmp_path / "source"
    index.save_snapshot(source, portable=True, deduplicate_smiles=True)
    raw = source.read_bytes()
    meta_len = int.from_bytes(raw[8:16], "little")
    metadata = json.loads(raw[16:16 + meta_len])
    limit = meta_len + metadata["smiles_bytes"]
    assert limit < sum(map(len, rows))
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    destination = tmp_path / "destination"
    destination.write_bytes(b"unchanged")
    with pytest.raises(ValueError, match="expanded SMILES"):
        loaded.save_snapshot(destination, portable=True, deduplicate_smiles=True,
                             max_metadata_bytes=limit)
    assert destination.read_bytes() == b"unchanged"


def test_deduplicated_lazy_resave_can_atomically_replace_source(tmp_path):
    rows = ["CCO", "C", "CCO", "invalid[["] * 20
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    source = tmp_path / "source"
    index.save_snapshot(source, portable=True, deduplicate_smiles=True)
    expected = source.read_bytes()
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    try:
        loaded.save_snapshot(source, portable=True, deduplicate_smiles=True)
    except OSError as error:
        # Windows may refuse atomic replacement while this index holds the
        # source open. The failure must leave the original file untouched.
        # The binding currently forwards io::Error as a message, so
        # `winerror` is not populated on this OSError.
        if sys.platform != "win32" or "(os error 5)" not in str(error):
            raise
        assert source.read_bytes() == expected
        assert loaded.get_smiles(0) == rows[0]
        alternative = tmp_path / "alternative"
        loaded.save_snapshot(alternative, portable=True, deduplicate_smiles=True)
        assert alternative.read_bytes() == expected
    assert source.read_bytes() == expected
    reread = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    assert reread.search_threshold("CCO", 0.7, k=20) == index.search_threshold("CCO", 0.7, k=20)


@pytest.mark.parametrize("noncanonical", ["reordered", "duplicate"])
def test_deduplicated_lazy_resave_normalizes_valid_noncanonical_dictionary(tmp_path, noncanonical):
    import hashlib
    import json
    import struct

    rows = ["C", "O"] if noncanonical == "reordered" else ["C", "C"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    source = tmp_path / "source"
    index.save_snapshot(source, portable=True, deduplicate_smiles=True)
    canonical = source.read_bytes()
    meta_len = int.from_bytes(canonical[8:16], "little")
    meta = json.loads(canonical[16:16 + meta_len])
    pos = 16 + meta_len
    core_len = int.from_bytes(canonical[pos:pos + 8], "little")
    core = canonical[pos + 8:pos + 8 + core_len]
    values = ["O", "C"] if noncanonical == "reordered" else ["C", "C"]
    ids = [1, 0] if noncanonical == "reordered" else [0, 1]
    dictionary = struct.pack("<I", len(values))
    for value in values:
        encoded = value.encode()
        dictionary += struct.pack("<I", len(encoded)) + encoded
    dictionary += b"".join(struct.pack("<I", value) for value in ids)
    meta["smiles_bytes"] = len(dictionary)
    meta["smiles_digest"] = list(hashlib.sha256(dictionary).digest())
    encoded_meta = json.dumps(meta, separators=(",", ":")).encode()
    prefix = b"CHPYIDX4" + len(encoded_meta).to_bytes(8, "little") + encoded_meta + len(core).to_bytes(8, "little") + core
    source.write_bytes(prefix + hashlib.sha256(prefix).digest() + dictionary)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    destination = tmp_path / "normalized"
    loaded.save_snapshot(destination, portable=True, deduplicate_smiles=True)
    assert destination.read_bytes() == canonical
    restored = chematic.PreparedFingerprintIndex.load_snapshot(destination, max_entries=len(rows))
    assert [restored.get_smiles(i) for i in range(len(rows))] == rows


@pytest.mark.parametrize("mutation", ["append", "truncate"])
def test_deduplicated_lazy_resave_rejects_changed_source_length(tmp_path, mutation):
    rows = ["C", "CCO", "C"]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    source = tmp_path / "source"
    index.save_snapshot(source, portable=True, deduplicate_smiles=True)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=len(rows))
    assert loaded.get_smiles(0) == "C"
    original = source.read_bytes()
    source.write_bytes(original + b"x" if mutation == "append" else original[:-1])
    destination = tmp_path / "destination"
    destination.write_bytes(b"unchanged")
    with pytest.raises(ValueError, match="SMILES source length changed"):
        loaded.save_snapshot(destination, portable=True, deduplicate_smiles=True)
    assert destination.read_bytes() == b"unchanged"


@pytest.mark.parametrize("population_sorted", [False, True])
def test_snapshot_defaults_to_portable_with_explicit_legacy_option(tmp_path, population_sorted):
    rows = ["CCO", "invalid[[", "C", "CCO"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp="rdkit_ecfp4", population_sorted=population_sorted
    )
    for portable, magic in [(None, b"CHPYIDX4"), (False, b"CHPYIDX1")]:
        path = tmp_path / str(portable)
        if portable is None:
            index.save_snapshot(path)
        else:
            index.save_snapshot(path, portable=portable)
        assert path.read_bytes().startswith(magic)
        restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
        assert restored.failed_indices() == [1]
        assert [restored.get_smiles(i) for i in range(len(restored))] == ["CCO", "C", "CCO"]
        for threshold in (0.0, 0.7, 1.0):
            assert restored.search_threshold("CCO", threshold, k=10) == index.search_threshold(
                "CCO", threshold, k=10
            )


def test_default_portable_defers_smiles_integrity_until_access(tmp_path):
    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO", "C"])
    path = tmp_path / "index.cidx"
    index.save_snapshot(path)
    raw = bytearray(path.read_bytes())
    raw[-1] ^= 1
    path.write_bytes(raw)
    restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=2)
    assert restored.search("C", k=2) == index.search("C", k=2)
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        restored.get_smiles(0)


@pytest.mark.parametrize("deduplicate", [False, True])
@pytest.mark.parametrize("rows", [[], ["CCO", "invalid[[", "C", "CCO"]])
def test_snapshot_eager_smiles_verification_and_cache(tmp_path, deduplicate, rows):
    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "portable.idx"
    index.save_snapshot(path, deduplicate_smiles=deduplicate)
    lazy = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    verified = chematic.PreparedFingerprintIndex.load_snapshot(
        path, max_entries=len(rows), verify_smiles=True
    )
    assert verified.failed_indices() == index.failed_indices()
    assert verified.search("C", k=10) == index.search("C", k=10)
    expected = [index.get_smiles(i) for i in range(len(index))]
    raw = bytearray(path.read_bytes())
    raw[-1] ^= 1
    path.write_bytes(raw)
    # Verified data is cached; a later mutation is detected by a new reader.
    assert [verified.get_smiles(i) for i in range(len(verified))] == expected
    with pytest.raises(ValueError, match="SMILES metadata checksum"):
        chematic.PreparedFingerprintIndex.load_snapshot(
            path, max_entries=len(rows), verify_smiles=True
        )
    if expected:
        with pytest.raises(ValueError, match="SMILES metadata checksum"):
            lazy.get_smiles(0)


def test_eager_smiles_verification_accepts_legacy_snapshot(tmp_path):
    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO", "invalid[[", "C"])
    path = tmp_path / "legacy.idx"
    index.save_snapshot(path, portable=False)
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=3, verify_smiles=True)
    assert loaded.failed_indices() == [1]
    assert [loaded.get_smiles(i) for i in range(len(loaded))] == ["CCO", "C"]


@pytest.mark.parametrize("name", ["chpyidx2-1.3.11.idx", "chpyidx3-1.3.11.idx"])
def test_snapshots_written_by_1_3_11_need_a_rebuild_but_their_envelope_loads(tmp_path, name):
    source = pathlib.Path(__file__).parent / "fixtures" / "snapshot-envelopes" / name
    with pytest.raises(OSError, match="unsupported fingerprint algorithm epoch"):
        chematic.PreparedFingerprintIndex.load_snapshot(source, max_entries=5)
    # ecfp4 of these rows did not change, so the old envelope can be checked with
    # the current epoch written into it.
    data = bytearray(source.read_bytes())
    core = 24 + int.from_bytes(data[8:16], "little")
    end = core + int.from_bytes(data[core - 8:core], "little")
    epoch = core + 9 + data[core + 8] + 1
    data[epoch:epoch + 4] = chematic.fingerprint_version("ecfp4").to_bytes(4, "little")
    data[end - 32:end] = hashlib.sha256(data[core:end - 32]).digest()
    data[end:end + 32] = hashlib.sha256(data[:end]).digest()
    path = tmp_path / name
    path.write_bytes(data)
    rows = ["CCO", "invalid[[", "C", "c1ccccc1", "CCO"]
    loaded = chematic.PreparedFingerprintIndex.load_snapshot(
        path, max_entries=len(rows), verify_smiles=True
    )
    fresh = chematic.PreparedFingerprintIndex.from_smiles(rows)
    assert loaded.failed_indices() == [1]
    assert loaded.search_threshold("CCO", 0.0, k=10) == fresh.search_threshold("CCO", 0.0, k=10)


@pytest.mark.parametrize("deduplicate", [False, True])
@pytest.mark.parametrize("rows", [[], ["CCO", "C", "CCO"], ["invalid[[", "CCO", "invalid[[", "C"]])
def test_compact_snapshot_keeps_input_rows(tmp_path, deduplicate, rows):
    import json
    from chematic.mapped_snapshot import MappedSnapshot

    index = chematic.PreparedFingerprintIndex.from_smiles(rows)
    path = tmp_path / "index"
    index.save_snapshot(path, deduplicate_smiles=deduplicate)
    data = path.read_bytes()
    meta = json.loads(data[16:16 + int.from_bytes(data[8:16], "little")])
    accepted = [i for i, row in enumerate(rows) if row != "invalid[["]
    assert meta["original_indices"] == ([] if len(accepted) == len(rows) else accepted)

    loaded = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    assert loaded.failed_indices() == index.failed_indices()
    assert loaded.search_threshold("CCO", 0.0, k=10) == index.search_threshold("CCO", 0.0, k=10)
    assert sorted(row for row, _ in loaded.search("CCO", k=10)) == accepted

    legacy = tmp_path / "legacy"
    loaded.save_snapshot(legacy, portable=False)
    restored = chematic.PreparedFingerprintIndex.load_snapshot(legacy, max_entries=len(rows))
    assert restored.search_threshold("CCO", 0.0, k=10) == index.search_threshold("CCO", 0.0, k=10)

    if not rows:
        return
    header = chematic.PreparedFingerprintIndex.inspect_snapshot(path)
    query = bytes(256)
    with MappedSnapshot(path, version=header["producer_version"], profile=0,
                        max_entries=len(rows), _verify_input_rows=True) as mapped:
        hits = mapped.search(query, threshold=0.0, limit=10)
        assert sorted(row for row, _ in hits) == accepted
        assert mapped._input_rows == len(rows)
