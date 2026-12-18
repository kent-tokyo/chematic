import pytest

import chematic
from chematic.segmented_mapped_snapshot import SegmentedMappedSnapshot


def build_segments(tmp_path, chunks, mode="portable"):
    result = []
    for i, rows in enumerate(chunks):
        index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="ecfp4")
        path = tmp_path / f"segment-{i}.idx"
        if mode == "legacy":
            index.save_snapshot(path)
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
    refused = subprocess.run([sys.executable, str(script), "scan", *common,
                              "--reserve-bytes", str(1 << 80)], capture_output=True, text=True)
    assert refused.returncode != 0
    assert "insufficient free disk" in refused.stderr
