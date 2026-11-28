"""Coverage shards split the same test binaries without gaps or overlap."""

import json
import unittest

from scripts.checks.coverage_shard import assign, test_executables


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
        binaries = [{"name": f"t{index:02}", "executable": str(index), "manifest_path": "x"} for index in range(10)]
        slices = [assign(binaries, 4, shard) for shard in range(1, 5)]
        flattened = sorted(entry["name"] for part in slices for entry in part)
        self.assertEqual(flattened, [entry["name"] for entry in binaries])
        self.assertEqual([len(part) for part in slices], [3, 3, 2, 2])

    def test_shard_index_is_validated(self):
        with self.assertRaises(ValueError):
            assign([], 4, 0)
        with self.assertRaises(ValueError):
            assign([], 4, 5)


if __name__ == "__main__":
    unittest.main()
