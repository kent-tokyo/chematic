import importlib.util
import json
import pathlib
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np

path = pathlib.Path(__file__).resolve().parents[1] / "bench_search_scale.py"
spec = importlib.util.spec_from_file_location("bench_search_scale", path)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


class SearchScaleSafetyTests(unittest.TestCase):
    def test_in_memory_dataset_checks_the_bytes_and_row_count(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory) / "db.smi"
            source.write_bytes(b"CCO\nCCN\n")
            meta = {"db_rows": 2, "db_sha256": hashlib.sha256(source.read_bytes()).hexdigest()}
            self.assertEqual(bench.verified_database_rows(source, meta), ["CCO", "CCN"])
            source.write_bytes(b"CCO\nCCC\n")
            with self.assertRaisesRegex(ValueError, "hash differs"):
                bench.verified_database_rows(source, meta)
            source.write_bytes(b"CCO\nCCN")
            with self.assertRaisesRegex(ValueError, "missing newline"):
                bench.verified_database_rows(source, meta)
            source.write_bytes(b"CCO\nCCN\n")
            with self.assertRaisesRegex(ValueError, "row count"):
                bench.verified_database_rows(source, {**meta, "db_rows": 3})

    def test_peak_rss_normalizes_macos_bytes_to_kib(self):
        with patch.object(bench.resource, "getrusage", return_value=types.SimpleNamespace(ru_maxrss=4096)):
            with patch.object(bench.sys, "platform", "darwin"):
                self.assertEqual(bench.peak_rss_kib(), 4)
            with patch.object(bench.sys, "platform", "linux"):
                self.assertEqual(bench.peak_rss_kib(), 4096)

    def test_invalid_build_options_are_rejected_before_accessing_data(self):
        for args in [types.SimpleNamespace(arm="chematic", build_threads=0, portable=False),
                     types.SimpleNamespace(arm="fpsim2", build_threads=1, portable=True)]:
            with self.assertRaises(ValueError):
                bench.build(args)
        with self.assertRaises(ValueError):
            bench.worker(types.SimpleNamespace(arm="fpsim2", snapshot=pathlib.Path("unused")))

    def test_non_linux_cache_drop_does_not_invoke_sudo(self):
        with patch.object(bench.sys, "platform", "darwin"), patch.object(bench.subprocess, "run") as run:
            self.assertFalse(bench.drop_caches())
            run.assert_not_called()

    def test_exactness_reports_duplicate_and_out_of_range_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            out = pathlib.Path(directory)
            (out / "ref").mkdir()
            np.save(out / "ref" / "pop.npy", np.array([1, 1], dtype=np.uint16))
            np.save(out / "ref" / "q0.npy", np.array([1, 0], dtype=np.uint16))
            (out / "ref" / "query_pop.json").write_text(json.dumps([1]))
            hits = {(0, threshold): [0, 0, -1, 2] for threshold in bench.THRESHOLDS}
            for result in bench.grade(out, [{}], 2, hits).values():
                self.assertEqual(result["missing"], 0)
                self.assertEqual(result["extra"], 0)
                self.assertEqual(result["duplicates"], 1)
                self.assertEqual(result["invalid_ids"], 2)
                self.assertEqual(result["queries_differing"], 1)

    def test_incremental_grading_matches_batch_and_releases_hits(self):
        import gc
        import weakref
        class Hits(list):
            pass
        with tempfile.TemporaryDirectory() as directory:
            out = pathlib.Path(directory)
            (out / "ref").mkdir()
            np.save(out / "ref" / "pop.npy", np.array([1, 1], dtype=np.uint16))
            np.save(out / "ref" / "q0.npy", np.array([1, 0], dtype=np.uint16))
            (out / "ref" / "query_pop.json").write_text(json.dumps([1]))
            hits = {(0, threshold): [0, 0, -1, 2] for threshold in bench.THRESHOLDS}
            expected = bench.grade(out, [{}], 2, hits)
            grader = bench.GradeAccumulator(out, 1, 2)
            for threshold in reversed(bench.THRESHOLDS):
                batch = Hits(hits[(0, threshold)])
                reference = weakref.ref(batch)
                grader.add(0, threshold, batch)
                del batch
                gc.collect()
                self.assertIsNone(reference())
            self.assertEqual(grader.result, expected)
            grader.close()



class StreamingRefereeTests(unittest.TestCase):
    def test_single_pass_matches_seekable_input_with_rejections_and_fifo(self):
        import os
        import subprocess
        import sys
        import threading
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            source = root / "source.smi"
            lines = ["CCO", "invalid!", "C", "O", "CCN", "CC"] * 20
            source.write_text("\n".join(lines) + "\n")
            fifo = root / "source.fifo"
            use_fifo = hasattr(os, "mkfifo")
            if use_fifo:
                os.mkfifo(fifo)
            common = ["--rows", "12", "--queries", "4", "--query-start-line", "31",
                      "--query-stride", "3", "--workers", "1", "--omit-fingerprints"]
            normal = root / "normal"
            streamed = root / "streamed"
            subprocess.run([sys.executable, str(path), "prepare", "--smiles", str(source),
                            "--out", str(normal), *common], check=True, capture_output=True, text=True)
            def feed():
                try:
                    with fifo.open("w") as destination:
                        destination.write(source.read_text())
                except BrokenPipeError:
                    pass
            feeder = threading.Thread(target=feed, daemon=True) if use_fifo else None
            if feeder is not None:
                feeder.start()
            source_path = fifo if use_fifo else source
            subprocess.run([sys.executable, str(path), "prepare", "--smiles", str(source_path),
                            "--out", str(streamed), "--single-pass", *common],
                           check=True, capture_output=True, text=True, timeout=30)
            if feeder is not None:
                feeder.join(timeout=5)
                self.assertFalse(feeder.is_alive())
            self.assertEqual((normal / "db.smi").read_bytes(), (streamed / "db.smi").read_bytes())
            normal_meta = json.loads((normal / "queries.json").read_text())
            streamed_meta = json.loads((streamed / "queries.json").read_text())
            self.assertEqual(normal_meta["queries"], streamed_meta["queries"])
            for key in ("db_rows", "rejected_before_quota", "db_sha256"):
                self.assertEqual(normal_meta["meta"][key], streamed_meta["meta"][key])

    def test_prepare_can_omit_fingerprint_matrix_without_changing_dataset(self):
        import subprocess
        import sys
        with tempfile.TemporaryDirectory() as root:
            root = pathlib.Path(root)
            source = root / "source.smi"
            source.write_text("\n".join(["CCO", "C", "O", "CCN"] * 10) + "\n")
            outputs = [root / "dense", root / "stream"]
            for out, omit in zip(outputs, (False, True)):
                command = [sys.executable, str(path), "prepare", "--smiles", str(source),
                           "--rows", "10", "--queries", "2", "--query-start-line", "20",
                           "--query-stride", "1", "--workers", "1", "--out", str(out)]
                if omit:
                    command.append("--omit-fingerprints")
                subprocess.run(command, check=True, capture_output=True, text=True)
            self.assertEqual((outputs[0] / "db.smi").read_bytes(), (outputs[1] / "db.smi").read_bytes())
            dense = json.loads((outputs[0] / "queries.json").read_text())
            stream = json.loads((outputs[1] / "queries.json").read_text())
            self.assertEqual(dense["queries"], stream["queries"])
            self.assertEqual(dense["meta"]["db_sha256"], stream["meta"]["db_sha256"])
            self.assertTrue((outputs[0] / "fps.bin").exists())
            self.assertFalse((outputs[1] / "fps.bin").exists())
            overlap = root / "overlap"
            command = [sys.executable, str(path), "prepare", "--smiles", str(source),
                       "--rows", "10", "--queries", "2", "--query-start-line", "5",
                       "--query-stride", "1", "--workers", "1", "--out", str(overlap),
                       "--omit-fingerprints"]
            failed = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("overlaps", failed.stderr)
            self.assertFalse((overlap / "queries.json").exists())

    def test_streamed_reference_matches_matrix_reference_and_is_atomic(self):
        import contextlib
        import io
        import shutil
        smiles = ['CCO', 'C', 'O', 'c1ccccc1', 'CCN', 'N'] * 5
        queries = [{'smiles': 'CCO'}, {'smiles': 'N'}]
        with tempfile.TemporaryDirectory() as root:
            root = pathlib.Path(root)
            dense = root / 'dense'
            stream = root / 'stream'
            compact = root / 'compact'
            dense.mkdir()
            stream.mkdir()
            compact.mkdir()
            meta = {'db_rows': len(smiles)}
            data = json.dumps({'queries': queries, 'meta': meta})
            for directory in (dense, stream, compact):
                (directory / 'queries.json').write_text(data)
                (directory / 'db.smi').write_text('\n'.join(smiles) + '\n')
            (dense / 'fps.bin').write_bytes(b''.join(bench.rdkit_fp_bytes(smiles)))
            with contextlib.redirect_stdout(io.StringIO()):
                bench.referee(types.SimpleNamespace(out=dense))
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
                bench.referee_stream(types.SimpleNamespace(out=compact, chunk_size=7, compact=True))
            for name in ['pop.npy', 'q0.npy', 'q1.npy']:
                np.testing.assert_array_equal(np.load(dense / 'ref' / name), np.load(stream / 'ref' / name))
                np.testing.assert_array_equal(np.load(dense / 'ref' / name), np.load(compact / 'ref' / name))
            self.assertEqual(np.load(compact / 'ref' / 'q0.npy').dtype, np.uint8)
            for name in ['query_pop.json', 'hit_counts.json']:
                self.assertEqual(json.loads((dense / 'ref' / name).read_text()),
                                 json.loads((stream / 'ref' / name).read_text()))
                self.assertEqual(json.loads((dense / 'ref' / name).read_text()),
                                 json.loads((compact / 'ref' / name).read_text()))
            with self.assertRaises(FileExistsError):
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
            shutil.rmtree(stream / 'ref')
            (stream / 'db.smi').write_text('invalid[[' + '\n')
            with self.assertRaises(ValueError):
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
            self.assertFalse((stream / 'ref').exists())


class StreamingReferenceMutationTests(unittest.TestCase):
    def test_compact_reference_keeps_wide_intersections_for_large_queries(self):
        import contextlib
        import io
        with tempfile.TemporaryDirectory() as directory:
            out = pathlib.Path(directory)
            (out / "db.smi").write_text("synthetic-db\n")
            (out / "queries.json").write_text(json.dumps({
                "queries": [{"smiles": "synthetic-255"}, {"smiles": "synthetic-256"}],
                "meta": {"db_rows": 1},
            }))
            def make_fp(smiles):
                return [(b"\xff" * 31 + (b"\xfe" if value == "synthetic-255" else b"\xff")
                         + b"\0" * 224) for value in smiles]
            with patch.object(bench, "rdkit_fp_bytes", side_effect=make_fp), \
                 contextlib.redirect_stdout(io.StringIO()):
                bench.referee_stream(types.SimpleNamespace(out=out, chunk_size=1, compact=True))
            low = np.load(out / "ref" / "q0.npy")
            high = np.load(out / "ref" / "q1.npy")
            self.assertEqual((low.dtype, int(low[0])), (np.dtype(np.uint8), 255))
            self.assertEqual((high.dtype, int(high[0])), (np.dtype(np.uint16), 256))

    def test_changed_input_is_rejected_and_all_mappings_are_closed(self):
        import hashlib
        import contextlib
        import io
        with tempfile.TemporaryDirectory() as root:
            out = pathlib.Path(root)
            contents = ("CCO\n" * 30).encode()
            (out / "db.smi").write_bytes(contents)
            (out / "queries.json").write_text(json.dumps({
                "queries": [{"smiles": "CCO"}],
                "meta": {"db_rows": 30, "db_sha256": hashlib.sha256(contents).hexdigest()},
            }))
            original_chunk = bench._stream_reference_chunk
            original_open = np.lib.format.open_memmap
            mappings = []
            mutated = False
            def open_mapping(*args, **kwargs):
                mapping = original_open(*args, **kwargs)
                mappings.append(mapping)
                return mapping
            def mutate_once(*args):
                nonlocal mutated
                result = original_chunk(*args)
                if not mutated:
                    with (out / "db.smi").open("ab") as source:
                        source.write(b"C\n")
                    mutated = True
                return result
            with patch.object(np.lib.format, "open_memmap", side_effect=open_mapping), \
                 patch.object(bench, "_stream_reference_chunk", side_effect=mutate_once), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(ValueError):
                    bench.referee_stream(types.SimpleNamespace(out=out, chunk_size=7))
            self.assertTrue(mutated)
            self.assertTrue(mappings)
            self.assertTrue(all(m._mmap.closed for m in mappings))
            self.assertFalse((out / "ref").exists())
            self.assertFalse(list(out.glob("ref-stream-*")))

    def test_same_length_mutation_is_detected_by_streamed_hash(self):
        import hashlib
        import contextlib
        import io
        with tempfile.TemporaryDirectory() as root:
            out = pathlib.Path(root)
            contents = b'CCO\n' * 3000
            path = out / 'db.smi'
            path.write_bytes(contents)
            (out / 'queries.json').write_text(json.dumps({
                'queries': [{'smiles': 'CCO'}],
                'meta': {'db_rows': 3000, 'db_sha256': hashlib.sha256(contents).hexdigest()},
            }))
            original = bench._stream_reference_chunk
            mutated = False
            def mutate_once(*args):
                nonlocal mutated
                result = original(*args)
                if not mutated:
                    with path.open('r+b') as source:
                        source.seek(11000)
                        source.write(b'NCC\n')
                    mutated = True
                return result
            with patch.object(bench, '_stream_reference_chunk', side_effect=mutate_once), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, 'hash differs'):
                    bench.referee_stream(types.SimpleNamespace(out=out, chunk_size=7))
            self.assertTrue(mutated)
            self.assertFalse((out / 'ref').exists())


class ExactArithmeticTests(unittest.TestCase):
    def test_uint16_fast_path_matches_int64_at_boundaries_and_random_values(self):
        rng = np.random.default_rng(517)
        pop = np.concatenate((np.array([0, 1, 2048, 65535], dtype=np.uint16),
                              rng.integers(0, 65536, 10000, dtype=np.uint16)))
        counts = np.concatenate((np.array([0, 1, 0, 65535], dtype=np.uint16),
                                 rng.integers(0, 65536, 10000, dtype=np.uint16)))
        for b in (0, 1, 2048):
            for threshold in bench.THRESHOLDS:
                c64 = counts.astype(np.int64)
                union = pop.astype(np.int64) + b - c64
                expected = (c64 * 100 >= round(threshold * 100) * union) & (union > 0)
                np.testing.assert_array_equal(bench.expected_mask(counts, pop, b, threshold), expected)
                self.assertEqual(bench._score_dtype(counts, pop, b, threshold), np.int32)
        self.assertEqual(bench._score_dtype(counts.astype(np.int64), pop, 1, 0.7), np.int64)
        self.assertEqual(bench._score_dtype(counts, pop, 2049, 0.7), np.int64)


if __name__ == "__main__":
    unittest.main()
