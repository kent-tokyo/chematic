"""The CI shard planner must include new integration tests automatically."""

import tempfile
import unittest
from pathlib import Path

from scripts.checks.ci_integration_shard import (
    assign_packages,
    test_target_names,
    unregistered_tests,
)


class ShardTests(unittest.TestCase):
    def test_all_test_packages_are_assigned_once(self):
        metadata = {
            "workspace_members": ["core", "mol", "new", "empty"],
            "packages": [
                {"id": "core", "name": "core", "targets": [{"kind": ["test"]}]},
                {"id": "mol", "name": "mol", "targets": [{"kind": ["test"]}] * 3},
                {"id": "new", "name": "new", "targets": [{"kind": ["test"]}]},
                {"id": "empty", "name": "empty", "targets": [{"kind": ["lib"]}]},
                {"id": "external", "name": "external", "targets": [{"kind": ["test"]}]},
            ],
        }
        shards = assign_packages(metadata, 2)
        self.assertEqual(sorted(sum(shards, [])), ["core", "mol", "new"])
        self.assertEqual(shards, assign_packages(metadata, 2))
        self.assertTrue(all(shards))

    def test_slow_packages_are_spread_across_shards(self):
        names = ["chematic-3d", "chematic-chem", "chematic-cip", "chematic-inchi", "other"]
        metadata = {
            "workspace_members": names,
            "packages": [
                {"id": name, "name": name, "targets": [{"kind": ["test"]}]}
                for name in names
            ],
        }
        shards = assign_packages(metadata, 2)
        first = next(shard for shard in shards if "chematic-chem" in shard)
        self.assertNotIn("chematic-3d", first)
        self.assertEqual(sorted(sum(shards, [])), sorted(names))

    def test_gated_targets_are_not_named(self):
        metadata = {
            "packages": [
                {"name": "a", "targets": [
                    {"kind": ["lib"], "name": "a"},
                    {"kind": ["test"], "name": "all"},
                    {"kind": ["test"], "name": "serde", "required-features": ["serde"]},
                ]},
                {"name": "unselected", "targets": [{"kind": ["test"], "name": "other"}]},
            ],
        }
        self.assertEqual(test_target_names(metadata, ["a"]), ["all"])

    def test_file_missing_from_aggregate_is_reported(self):
        with tempfile.TemporaryDirectory() as directory:
            tests = Path(directory) / "tests"
            tests.mkdir()
            (tests / "all.rs").write_text('#[path = "listed.rs"]\nmod listed;\n')
            for name in ("listed", "alone", "forgotten"):
                (tests / f"{name}.rs").write_text("")
            targets = [
                {"kind": ["test"], "src_path": str(tests / f"{name}.rs")}
                for name in ("all", "alone")
            ]
            metadata = {
                "workspace_members": ["a"],
                "packages": [{
                    "id": "a", "name": "a", "targets": targets,
                    "manifest_path": str(Path(directory) / "Cargo.toml"),
                }],
            }
            self.assertEqual(unregistered_tests(metadata), ["a/tests/forgotten.rs"])

    def test_rejects_empty_shards(self):
        metadata = {"workspace_members": [], "packages": []}
        with self.assertRaises(ValueError):
            assign_packages(metadata, 2)


if __name__ == "__main__":
    unittest.main()
