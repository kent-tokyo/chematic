import pytest

import chematic
from chematic.segmented_mapped_snapshot import SegmentedMappedSnapshot


def build_segments(tmp_path, chunks, mode="portable"):
    result = []
    for i, rows in enumerate(chunks):
        index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="ecfp4")
        path = tmp_path / f"segment-{i}.idx"
        if mode == "legacy":
            index.save_snapshot(path, portable=False)
        else:
            index.save_snapshot(path, portable=True, deduplicate_smiles=(mode == "deduplicated"))
        result.append((path, len(rows)))
    return result


@pytest.mark.parametrize("mode", ["legacy", "portable", "deduplicated"])
def test_segmented_search_matches_full_index_with_ties_and_rejected_rows(tmp_path, mode):
    chunks = [["C", "bad[[", "CCO", "bad[["], ["O", "CCO", "C"], ["bad[[", "CCO"]]
    segments = build_segments(tmp_path, chunks, mode=mode)
    full = chematic.PreparedFingerprintIndex.from_smiles(sum(chunks, []), fp="ecfp4")
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    for smiles in ("C", "CCO", "N"):
        query = chematic.from_smiles(smiles).ecfp4()
        for threshold in (0.0, 0.5, 0.7, 1.0):
            for limit in (0, 1, 3, 20):
                assert scanner.search(query, threshold=threshold, limit=limit) == (
                    full.search_threshold(smiles, threshold, k=limit))


def test_segment_failure_never_returns_partial_hits(tmp_path):
    segments = build_segments(tmp_path, [["C", "CCO"], ["O", "CCO"]])
    segments[1][0].write_bytes(b"corrupt")
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    with pytest.raises(ValueError):
        scanner.search(chematic.from_smiles("CCO").ecfp4(), threshold=0, limit=10)
    with pytest.raises(ValueError):
        scanner.search(chematic.from_smiles("CCO").ecfp4(), limit=0)


def test_segment_declared_range_and_arguments_are_checked(tmp_path):
    segments = build_segments(tmp_path, [["bad[[", "bad[[", "CCO"]])
    scanner = SegmentedMappedSnapshot([(segments[0][0], 2)], version=chematic.__version__, profile=0)
    with pytest.raises(ValueError, match="input_rows differs"):
        scanner.search(chematic.from_smiles("CCO").ecfp4())
    for bad in (-1, True):
        with pytest.raises(ValueError):
            SegmentedMappedSnapshot([(segments[0][0], bad)], version=chematic.__version__, profile=0)
    empty = SegmentedMappedSnapshot([], version=chematic.__version__, profile=0)
    with pytest.raises(ValueError):
        empty.search(b"short")
    assert empty.search(bytes(256)) == []


def test_segment_trailing_rejected_rows_must_match_declared_count(tmp_path):
    segments = build_segments(tmp_path, [["CCO", "bad[[", "bad[["], ["O"]])
    query = chematic.from_smiles("CCO").ecfp4()
    for declared in (1, 2, 4):
        scanner = SegmentedMappedSnapshot([(segments[0][0], declared), segments[1]],
                                           version=chematic.__version__, profile=0)
        with pytest.raises(ValueError, match="input_rows differs"):
            scanner.search(query)


def test_all_rejected_segment_keeps_global_row_numbers(tmp_path):
    chunks = [["bad[[", "bad[["], ["CCO"]]
    segments = build_segments(tmp_path, chunks)
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    assert scanner.search(chematic.from_smiles("CCO").ecfp4(), threshold=1) == [(2, 1.0)]
    incorrect = SegmentedMappedSnapshot([(segments[0][0], 1), segments[1]],
                                       version=chematic.__version__, profile=0)
    with pytest.raises(ValueError, match="input_rows differs"):
        incorrect.search(chematic.from_smiles("CCO").ecfp4())


def test_repeat_benchmark_validates_results_and_disk_reserve(tmp_path):
    import json
    import subprocess
    import sys
    from pathlib import Path

    index = chematic.PreparedFingerprintIndex.from_smiles(["C", "O", "CCO"], fp="rdkit_ecfp4")
    snapshot = tmp_path / "repeat.idx"
    index.save_snapshot(snapshot, portable=True)
    queries = tmp_path / "queries.json"
    queries.write_text(json.dumps({"queries": [{"smiles": "CCO"}]}))
    reference = tmp_path / "reference.json"
    script = Path(__file__).resolve().parents[3] / "scripts/benchmarks/bench_segmented_repeat.py"
    common = ["--snapshot", str(snapshot), "--reference", str(reference), "--queries", str(queries),
              "--segment-rows", "3", "--segments", "3", "--thresholds", "0.3", "0.7"]
    subprocess.run([sys.executable, str(script), "reference", *common], check=True, capture_output=True)
    result = subprocess.run([sys.executable, str(script), "scan", *common, "--reserve-bytes", "0"],
                            check=True, capture_output=True, text=True)
    assert json.loads(result.stdout)["logical_rows"] == 9
    bound = subprocess.run([sys.executable, str(script), "scan", *common, "--reserve-bytes", "0", "--bind-manifest"],
                           check=True, capture_output=True, text=True)
    assert json.loads(bound.stdout)["manifest_bound"] is True
    selected = [*common, "--bind-manifest", "--selected", "0", "2"]
    subprocess.run([sys.executable, str(script), "reference", *selected], check=True, capture_output=True)
    result = subprocess.run([sys.executable, str(script), "scan", *selected, "--reserve-bytes", "0"],
                            check=True, capture_output=True, text=True)
    assert json.loads(result.stdout)["searched_rows"] == 6
    refused = subprocess.run([sys.executable, str(script), "scan", *selected,
                              "--reserve-bytes", str(1 << 80)], capture_output=True, text=True)
    assert refused.returncode != 0
    assert "insufficient free disk" in refused.stderr


def test_manifest_binds_order_and_valid_snapshot_bytes(tmp_path):
    import json

    segments = build_segments(tmp_path, [["C", "CCO"], ["O", "CCO"]])
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    manifest = json.loads(json.dumps(scanner.build_manifest()))
    paths = [path for path, _ in segments]
    bound = SegmentedMappedSnapshot.from_manifest(paths, manifest, version=chematic.__version__, profile=0)
    query = chematic.from_smiles("CCO").ecfp4()
    assert bound.search(query, threshold=0, limit=10) == scanner.search(query, threshold=0, limit=10)
    # The bound object owns immutable copies of expected identities.
    manifest["segments"][0]["sha256"] = "0" * 64
    assert bound.search(query, threshold=0, limit=10) == scanner.search(query, threshold=0, limit=10)
    # A valid but different snapshot with the same row count must not pass.
    paths[1].write_bytes(paths[0].read_bytes())
    with pytest.raises(ValueError, match="segment 1.*manifest"):
        bound.search(query, threshold=0, limit=10)
    with pytest.raises(ValueError, match="segment 1.*manifest"):
        bound.search(query, limit=0)
    with pytest.raises(ValueError, match="segment 1.*manifest"):
        bound.build_manifest()


def test_manifest_rejects_reordering_and_malformed_records(tmp_path):
    segments = build_segments(tmp_path, [["C", "CCO"], ["O", "CCO"]])
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    manifest = scanner.build_manifest()
    paths = [path for path, _ in segments]
    reversed_scanner = SegmentedMappedSnapshot.from_manifest(paths[::-1], manifest,
                                                             version=chematic.__version__, profile=0)
    with pytest.raises(ValueError, match="segment 0.*manifest"):
        reversed_scanner.search(chematic.from_smiles("CCO").ecfp4())
    for invalid in [
        {**manifest, "version": True},
        {**manifest, "profile": True},
        {**manifest, "extra": 1},
        {**manifest, "segments": [{**manifest["segments"][0], "sha256": "g" * 64}, manifest["segments"][1]]},
        {**manifest, "segments": [{**manifest["segments"][0], "rows": True}, manifest["segments"][1]]},
    ]:
        with pytest.raises(ValueError):
            SegmentedMappedSnapshot.from_manifest(paths, invalid, version=chematic.__version__, profile=0)
    with pytest.raises(ValueError):
        SegmentedMappedSnapshot.from_manifest(paths[:1], manifest, version=chematic.__version__, profile=0)


def test_manifest_detects_different_valid_bytes_of_identical_length(tmp_path):
    def raw_core(smiles, name):
        path = tmp_path / name
        index = chematic.PreparedFingerprintIndex.from_smiles([smiles], fp="ecfp4")
        # Dense CHFPIDX1 rows: the length does not depend on the bits.
        index.save_snapshot(path, portable=False)
        data = path.read_bytes()
        size_pos = 16 + int.from_bytes(data[8:16], "little")
        length = int.from_bytes(data[size_pos:size_pos + 8], "little")
        path.write_bytes(data[size_pos + 8:size_pos + 8 + length])
        return path

    first = raw_core("Cl", "first.idx")
    replacement = raw_core("Br", "replacement.idx")
    assert first.stat().st_size == replacement.stat().st_size
    assert first.read_bytes() != replacement.read_bytes()
    scanner = SegmentedMappedSnapshot([(first, 1)], version=chematic.__version__, profile=0)
    manifest = scanner.build_manifest()
    bound = SegmentedMappedSnapshot.from_manifest([first], manifest, version=chematic.__version__, profile=0)
    first.write_bytes(replacement.read_bytes())
    with pytest.raises(ValueError, match="differs from the manifest"):
        bound.search(chematic.from_smiles("Cl").ecfp4())


def test_manifest_hashes_private_copy_if_source_changes_during_search(tmp_path, monkeypatch):
    import chematic.segmented_mapped_snapshot as module

    segments = build_segments(tmp_path, [["C"], ["O"]])
    first, replacement = segments[0][0], segments[1][0]
    original = SegmentedMappedSnapshot([segments[0]], version=chematic.__version__, profile=0)
    bound = SegmentedMappedSnapshot.from_manifest([first], original.build_manifest(),
                                                  version=chematic.__version__, profile=0)
    real_mapped = module.MappedSnapshot
    changed = False
    class ReplaceAfterCopy(real_mapped):
        def __enter__(self):
            nonlocal changed
            result = super().__enter__()
            if not changed:
                first.write_bytes(replacement.read_bytes())
                changed = True
            return result
    monkeypatch.setattr(module, "MappedSnapshot", ReplaceAfterCopy)
    query = chematic.from_smiles("C").ecfp4()
    assert bound.search(query, threshold=1) == [(0, 1.0)]
    with pytest.raises(ValueError, match="differs from the manifest"):
        bound.search(query, threshold=1)


def test_manifest_selection_keeps_global_ids_and_skips_unselected_files(tmp_path):
    chunks = [["C", "bad[[", "CCO", "bad[["], ["O", "CCO", "C"], ["bad[[", "CCO"]]
    segments = build_segments(tmp_path, chunks)
    full = chematic.PreparedFingerprintIndex.from_smiles(sum(chunks, []), fp="ecfp4")
    plain = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    bound = SegmentedMappedSnapshot.from_manifest([p for p, _ in segments], plain.build_manifest(),
                                                  version=chematic.__version__, profile=0)
    query = chematic.from_smiles("CCO").ecfp4()
    for threshold in (0.0, 0.7, 1.0):
        for limit in (1, 10):
            expected = [hit for hit in full.search_threshold("CCO", threshold, k=len(sum(chunks, [])))
                        if hit[0] < 4 or hit[0] >= 7][:limit]
            assert bound.search(query, threshold=threshold, limit=limit, selected_segments=[0, 2]) == expected
            assert bound.search(query, threshold=threshold, limit=limit, selected_segments=[0, 1, 2]) == (
                full.search_threshold("CCO", threshold, k=limit))
    # Unselected files are deliberately not checked, even when absent.
    segments[1][0].unlink()
    assert bound.search(query, threshold=1, limit=10, selected_segments=[0, 2]) == [(2, 1.0), (8, 1.0)]
    with pytest.raises(OSError):
        bound.search(query, selected_segments=[0, 1, 2])
    with pytest.raises(ValueError, match="requires a bound manifest"):
        plain.search(query, selected_segments=[0])
    for invalid in ([], [2, 0], [0, 0], [-1], [3], [True]):
        with pytest.raises(ValueError, match="strictly increasing"):
            bound.search(query, selected_segments=invalid)


@pytest.mark.parametrize("mode", ["whitespace", "escaped-key"])
def test_segment_count_accepts_valid_noncanonical_metadata(tmp_path, mode):
    import hashlib
    import json

    segments = build_segments(tmp_path, [["C", "bad[[", "O", "bad[["]], mode="portable")
    path = segments[0][0]
    data = path.read_bytes()
    old_len = int.from_bytes(data[8:16], "little")
    old_meta_end = 16 + old_len
    metadata = json.loads(data[16:old_meta_end])
    new_meta = json.dumps(metadata, indent=2).encode()
    if mode == "escaped-key":
        new_meta = new_meta.replace(b'"failed_indices"', b'"failed_\\u0069ndices"')
    core_size = int.from_bytes(data[old_meta_end:old_meta_end + 8], "little")
    old_end = old_meta_end + 8 + core_size
    prefix = data[:8] + len(new_meta).to_bytes(8, "little") + new_meta + data[old_meta_end:old_end]
    path.write_bytes(prefix + hashlib.sha256(prefix).digest() + data[old_end + 32:])
    scanner = SegmentedMappedSnapshot([(path, 4)], version=chematic.__version__, profile=0)
    manifest = scanner.build_manifest()
    bound = SegmentedMappedSnapshot.from_manifest([path], manifest, version=chematic.__version__, profile=0)
    assert bound.search(chematic.from_smiles("O").ecfp4(), threshold=1) == [(2, 1.0)]
    bad_count = SegmentedMappedSnapshot([(path, 3)], version=chematic.__version__, profile=0)
    with pytest.raises(ValueError, match="input_rows differs"):
        bad_count.search(chematic.from_smiles("O").ecfp4())


def test_validated_failed_row_count_matches_full_json_across_mappings():
    import json
    import random
    from array import array
    from chematic.chematic import _parse_mapped_metadata
    from chematic.mapped_snapshot import _failed_rows_from_validated_metadata

    rng = random.Random(0xC0FFEE)
    for case in range(200):
        count = rng.randrange(400)
        failed = sorted(rng.sample(range(count), rng.randrange(count + 1)))
        rejected = set(failed)
        accepted = [i for i in range(count) if i not in rejected]
        metadata = {"original_indices": accepted, "failed_indices": failed,
                    "population_sorted": bool(case % 2), "smiles_bytes": 0,
                    "smiles_digest": [0] * 32}
        raw = json.dumps(metadata, indent=(2 if case % 3 == 0 else None)).encode()
        if case % 4 == 0:
            raw = raw.replace(b'"failed_indices"', b'"failed_\\u0069ndices"')
        packed, _, _ = _parse_mapped_metadata(raw, len(accepted))
        ids = array("Q")
        ids.frombytes(packed)
        assert list(ids) == accepted
        assert len(ids) + _failed_rows_from_validated_metadata(raw) == count


@pytest.mark.parametrize("mode", ["legacy", "portable", "deduplicated"])
@pytest.mark.parametrize("threshold,limit", [(0.0, 10), (0.7, 3), (1.0, 2), (0.0, 0)])
def test_search_many_matches_individual_search_and_opens_each_segment_once(
        tmp_path, monkeypatch, mode, threshold, limit):
    import chematic.segmented_mapped_snapshot as module

    chunks = [["C", "invalid[[", "CCO"], ["O", "CCO", "C"], ["bad[[", "CCO"]]
    segments = build_segments(tmp_path, chunks, mode=mode)
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    queries = [chematic.from_smiles(s).ecfp4() for s in ("C", "CCO", "N")]
    expected = [scanner.search(q, threshold=threshold, limit=limit) for q in queries]
    original = module.MappedSnapshot
    opened = []

    def counted(path, **kwargs):
        opened.append(path)
        return original(path, **kwargs)

    monkeypatch.setattr(module, "MappedSnapshot", counted)
    assert scanner.search_many(iter(queries), threshold=threshold, limit=limit) == expected
    assert opened == [str(path) for path, _ in segments]


def test_search_many_manifest_selection_and_late_failure_are_atomic(tmp_path):
    segments = build_segments(tmp_path, [["C", "CCO"], ["O", "CCO"], ["N", "C"]])
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    manifest = scanner.build_manifest()
    bound = SegmentedMappedSnapshot.from_manifest(
        [path for path, _ in segments], manifest, version=chematic.__version__, profile=0
    )
    queries = [chematic.from_smiles(s).ecfp4() for s in ("C", "CCO")]
    assert bound.search_many(queries, threshold=0, limit=5, selected_segments=[0, 2]) == [
        bound.search(q, threshold=0, limit=5, selected_segments=[0, 2]) for q in queries
    ]
    segments[1][0].write_bytes(b"corrupt")
    with pytest.raises(ValueError):
        bound.search_many(queries, limit=0)
    # Unselected segments are deliberately not read; offsets are manifest-bound.
    assert bound.search_many(queries, selected_segments=[0, 2])


@pytest.mark.parametrize("mode", ["legacy", "portable", "deduplicated"])
@pytest.mark.parametrize("selected", [[0, 1], [1]])
def test_search_many_supports_per_query_thresholds_and_limits(tmp_path, mode, selected, monkeypatch):
    import chematic.segmented_mapped_snapshot as module

    segments = build_segments(tmp_path, [["C", "CCO", "bad!"], ["N", "CCO", "C"]], mode=mode)
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    bound = SegmentedMappedSnapshot.from_manifest(
        [path for path, _ in segments], scanner.build_manifest(),
        version=chematic.__version__, profile=0,
    )
    queries = [chematic.from_smiles(s).ecfp4() for s in ("C", "CCO", "N", "CCO")]
    thresholds = [0.0, 1.0, 0.7, 0.5]
    limits = [3, 1, 0, 2]
    expected = [bound.search(q, threshold=t, limit=k, selected_segments=selected)
                for q, t, k in zip(queries, thresholds, limits)]
    original = module.MappedSnapshot
    opened = []

    def counted(path, **kwargs):
        opened.append(path)
        return original(path, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(module, "MappedSnapshot", counted)
        assert bound.search_many(iter(queries), thresholds=iter(thresholds), limits=iter(limits),
                                 selected_segments=selected) == expected
    assert opened == [str(segments[i][0]) for i in selected]
    assert expected[2] == []
    assert bound.search_many(queries, thresholds=thresholds, limit=2, selected_segments=selected) == [
        bound.search(q, threshold=t, limit=2, selected_segments=selected)
        for q, t in zip(queries, thresholds)
    ]
    assert bound.search_many(queries, threshold=0.5, limits=limits, selected_segments=selected) == [
        bound.search(q, threshold=0.5, limit=k, selected_segments=selected)
        for q, k in zip(queries, limits)
    ]


def test_search_many_rejects_bad_inputs_before_opening_segments(tmp_path, monkeypatch):
    import itertools
    import chematic.segmented_mapped_snapshot as module

    segments = build_segments(tmp_path, [["C"]])
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    monkeypatch.setattr(module, "MappedSnapshot", lambda *a, **kw: pytest.fail("opened a segment"))
    query = chematic.from_smiles("C").ecfp4()
    for queries in ([], [b"short"], query, itertools.repeat(query, 1025)):
        with pytest.raises(ValueError):
            scanner.search_many(queries)
    for kwargs in ({"limit": -1}, {"limit": 1_000_001}, {"threshold": float("nan")},
                   {"selected_segments": [0]}):
        with pytest.raises(ValueError):
            scanner.search_many([query], **kwargs)
    for kwargs in ({"thresholds": []}, {"thresholds": [float("nan")]},
                   {"thresholds": ["bad"]}, {"thresholds": [10 ** 1000]},
                   {"thresholds": itertools.repeat(0.5)},
                   {"limits": []}, {"limits": [-1]}, {"limits": [True]},
                   {"limits": [1_000_001]}, {"limits": itertools.repeat(1)}):
        with pytest.raises(ValueError):
            scanner.search_many([query], **kwargs)
    with pytest.raises(ValueError, match="one-million-hit"):
        scanner.search_many([query, query], limits=[500_001, 500_000])


def test_search_many_rejects_unbounded_segment_selection(tmp_path):
    import itertools

    segments = build_segments(tmp_path, [["C"], ["O"]])
    scanner = SegmentedMappedSnapshot(segments, version=chematic.__version__, profile=0)
    bound = SegmentedMappedSnapshot.from_manifest(
        [path for path, _ in segments], scanner.build_manifest(),
        version=chematic.__version__, profile=0,
    )
    with pytest.raises(ValueError, match="strictly increasing"):
        bound.search_many([chematic.from_smiles("C").ecfp4()],
                          selected_segments=itertools.cycle([0, 1]))


def test_batch_benchmark_validates_output_and_disk_reserve(tmp_path):
    import json
    import subprocess
    import sys
    from pathlib import Path

    path = tmp_path / "index.idx"
    chematic.PreparedFingerprintIndex.from_smiles(["C", "O"]).save_snapshot(path)
    script = Path(__file__).resolve().parents[3] / "scripts/benchmarks/bench_segmented_batch.py"
    command = [sys.executable, str(script), "--snapshot", str(path), "--rows", "2",
               "--segments", "2", "--queries", "C", "O", "--rounds", "2"]
    result = subprocess.run([*command, "--reserve-bytes", "0"], capture_output=True, text=True, check=True)
    payload = json.loads(result.stdout)
    assert len(payload["samples"]) == 4
    assert payload["same_file_repeated"] is True
    rdkit_path = tmp_path / "rdkit.idx"
    chematic.PreparedFingerprintIndex.from_smiles(["C", "O"], fp="rdkit_ecfp4").save_snapshot(rdkit_path)
    rdkit_command = [sys.executable, str(script), "--snapshot", str(rdkit_path), "--rows", "2",
                     "--segments", "1", "--profile", "6", "--queries", "C", "O", "--rounds", "1",
                     "--reserve-bytes", "0"]
    rdkit_result = subprocess.run(rdkit_command, capture_output=True, text=True, check=True)
    assert json.loads(rdkit_result.stdout)["profile"] == 6
    refused = subprocess.run([*command, "--reserve-bytes", str(1 << 80)], capture_output=True, text=True)
    assert refused.returncode != 0
    assert "insufficient free disk" in refused.stderr
    invalid = subprocess.run([sys.executable, str(script), "--snapshot", str(tmp_path / "missing"),
                              "--rows", "2", "--queries", "C", "--limit", "1000001"],
                             capture_output=True, text=True)
    assert invalid.returncode != 0
    assert "aggregate hit limit" in invalid.stderr
