import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

path = Path(__file__).resolve().parents[1] / "bench_lazy_dictionary_resave.py"
spec = importlib.util.spec_from_file_location("bench_lazy_dictionary_resave", path)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


class LazyResaveBenchmarkTests(unittest.TestCase):
    def test_compare_files_checks_chunk_boundaries_and_lengths(self):
        with tempfile.TemporaryDirectory() as directory:
            left, right = Path(directory) / "left", Path(directory) / "right"
            data = b"a" * (1024 * 1024 + 17)
            left.write_bytes(data)
            right.write_bytes(data)
            a, b = bench.compare_files(left, right)
            self.assertEqual(a, b)
            right.write_bytes(data[:-1] + b"b")
            with self.assertRaises(AssertionError):
                bench.compare_files(left, right)
            right.write_bytes(data[:-1])
            with self.assertRaises(AssertionError):
                bench.compare_files(left, right)

    def test_convert_and_resave_roundtrip(self):
        import chematic
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source = directory / "plain"
            converted = directory / "converted"
            out = directory / "copy"
            chematic.PreparedFingerprintIndex.from_smiles(["CCO", "C", "CCO"]).save_snapshot(source, portable=True)
            env = os.environ.copy()
            for mode, input_path, output_path in (("convert", source, converted), ("run", converted, out)):
                subprocess.run([sys.executable, str(path), mode, "--source", str(input_path),
                                "--output", str(output_path), "--rows", "3"],
                               check=True, capture_output=True, env=env)
            self.assertEqual(converted.read_bytes(), out.read_bytes())


if __name__ == "__main__":
    unittest.main()
