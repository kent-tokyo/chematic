"""Coverage shards split the same test binaries without gaps or overlap."""

import json
import os
import stat
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from scripts.checks.coverage_shard import (
    assign,
    batches,
    load_weights,
    run_isolated,
    test_executables,
    test_names,
)

# Stands in for a libtest binary: lists five tests and runs the named ones.
FAKE_BINARY = """#!{python}
import os, sys
NAMES = ["a::one", "a::two", "b::three", "b::four", "c::five"]
if "--list" in sys.argv:
    print("\\n".join(f"{{name}}: test" for name in NAMES))
    sys.exit(0)
assert os.environ["RAYON_NUM_THREADS"] == "1"
picked = [name for name in NAMES if name in sys.argv and name != os.environ.get("DROP")]
print(f"running {{len(picked)}} tests")
for name in picked:
    print(f"test {{name}} ... ok")
sys.exit(101 if os.environ.get("FAIL") in picked else 0)
"""


def artifact(name, executable, test=True):
    return json.dumps({
        "reason": "compiler-artifact",
        "package_id": "path+file:///repo/crates/a#0.1.0",
        "manifest_path": "/repo/crates/a/Cargo.toml",
        "target": {"name": name},
        "profile": {"test": test},
        "executable": executable,
    })


class CoverageShardTests(unittest.TestCase):
    def test_only_test_executables_are_listed(self):
        lines = [
            artifact("b", "/t/b-1"),
            artifact("a", "/t/a-1"),
            artifact("lib", None),
            artifact("bin", "/t/bin", test=False),
            '{"reason": "build-finished", "success": true}',
            "Compiling a v0.1.0",
        ]
        names = [entry["executable"] for entry in test_executables(lines)]
        self.assertEqual(names, ["/t/a-1", "/t/b-1"])

    def test_shards_partition_every_binary_once(self):
        binaries = [
            {"name": f"t{index:02}", "executable": str(index), "manifest_path": "/r/crates/a/Cargo.toml", "target": f"t{index:02}"}
            for index in range(10)
        ]
        slices = [assign(binaries, 4, shard) for shard in range(1, 5)]
        flattened = sorted(entry["name"] for part in slices for entry in part)
        self.assertEqual(flattened, [entry["name"] for entry in binaries])
        self.assertEqual([len(part) for part in slices], [3, 3, 2, 2])

    def test_heavy_binaries_are_spread_by_weight(self):
        binaries = [
            {"name": name, "executable": name, "manifest_path": "/r/crates/a/Cargo.toml", "target": name}
            for name in ["big", "mid1", "mid2", "s1", "s2", "s3", "s4"]
        ]
        weights = {"a::big": 10, "a::mid1": 5, "a::mid2": 5}
        slices = [[entry["name"] for entry in assign(binaries, 2, shard, weights)] for shard in (1, 2)]
        # big (10) alone balances both mids (5 + 5); the 1s then alternate.
        self.assertEqual(sorted(slices[0]), ["big", "s1", "s3"])
        self.assertEqual(sorted(slices[1]), ["mid1", "mid2", "s2", "s4"])
        flattened = sorted(name for part in slices for name in part)
        self.assertEqual(flattened, sorted(entry["name"] for entry in binaries))

    def test_checked_in_weights_load(self):
        weights = load_weights()
        self.assertTrue(weights)
        self.assertTrue(all(value > 0 for value in weights.values()))

    def test_listing_keeps_tests_and_skips_benchmarks(self):
        self.assertEqual(test_names("a::one: test\nb::speed: benchmark\n\n"), ["a::one"])

    def test_batches_partition_every_test_and_separate_neighbours(self):
        names = [f"t{index}" for index in range(10)]
        parts = batches(names, 4)
        self.assertEqual(sorted(name for part in parts for name in part), names)
        self.assertEqual(parts[0], ["t0", "t4", "t8"])
        self.assertEqual(batches(["only"], 4), [["only"]])

    def run_fake(self, **extra):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "fake")
            path.write_text(FAKE_BINARY.format(python=sys.executable))
            path.chmod(path.stat().st_mode | stat.S_IXUSR)
            output = StringIO()
            with redirect_stdout(output):
                status = run_isolated({"executable": str(path)}, directory, dict(os.environ, **extra))
            return status, output.getvalue()

    def test_isolated_run_executes_every_test_once(self):
        status, output = self.run_fake()
        self.assertEqual(status, 0)
        self.assertEqual(output.count("... ok"), 5)

    def test_isolated_run_reports_failures_and_unmatched_tests(self):
        self.assertNotEqual(self.run_fake(FAIL="b::four")[0], 0)
        self.assertNotEqual(self.run_fake(DROP="b::four")[0], 0)

    def test_shard_index_is_validated(self):
        with self.assertRaises(ValueError):
            assign([], 4, 0)
        with self.assertRaises(ValueError):
            assign([], 4, 5)


if __name__ == "__main__":
    unittest.main()
