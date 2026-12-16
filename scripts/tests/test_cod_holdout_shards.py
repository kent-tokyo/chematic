"""Partition integrity checks for audited COD holdouts."""
import importlib.util
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


MODULE = Path(__file__).resolve().parents[1] / "validation" / "cod_holdout_shards.py"
spec = importlib.util.spec_from_file_location("cod_holdout_shards", MODULE)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
merge_spec = importlib.util.spec_from_file_location(
    "merge_cod_holdout_shards", MODULE.with_name("merge_cod_holdout_shards.py")
)
merge_mod = importlib.util.module_from_spec(merge_spec)
merge_spec.loader.exec_module(merge_mod)


class ShardTest(unittest.TestCase):
    def setUp(self):
        self.split = {
            "source_sha256": "source",
            "invalid_exclusions": [],
            "eligibility": {"eligible_holdout_records": 6},
            "rows": [
                {"index": i, "name": f"record-{i}", "split": "holdout", "scaffold_sha256": f"{i // 2:064x}"}
                for i in range(6)
            ],
        }
        self.split_bytes = mod.json_bytes(self.split)
        self.audit = {
            "split_sha256": mod.digest(self.split_bytes),
            "source_sha256": "source",
            "invalid_exclusion_count": 0,
            "overlaps": [],
            "rule": "parent clean",
        }
        self.audit_bytes = mod.json_bytes(self.audit)

    def test_partitions_are_disjoint_complete_and_scaffold_intact(self):
        outputs = mod.shard(self.split_bytes, self.audit_bytes, 3)
        seen = set()
        scaffold_parts = {}
        for part, (split_bytes, audit_bytes) in enumerate(outputs):
            split, audit = json.loads(split_bytes), json.loads(audit_bytes)
            self.assertEqual(audit["split_sha256"], mod.digest(split_bytes))
            rows = [r for r in split["rows"] if r["split"] == "holdout"]
            self.assertEqual(split["eligibility"]["eligible_holdout_records"], len(rows))
            for row in rows:
                self.assertNotIn(row["index"], seen)
                seen.add(row["index"])
                self.assertEqual(scaffold_parts.setdefault(row["scaffold_sha256"], part), part)
        self.assertEqual(seen, set(range(6)))

    def test_rejects_mismatched_or_unclean_audit(self):
        self.audit["overlaps"] = ["overlap"]
        with self.assertRaises(ValueError):
            mod.shard(self.split_bytes, mod.json_bytes(self.audit), 3)
        self.audit["overlaps"] = []
        self.audit["split_sha256"] = "wrong"
        with self.assertRaises(ValueError):
            mod.shard(self.split_bytes, mod.json_bytes(self.audit), 3)

    def test_merge_preserves_rows_and_rejects_missing_or_duplicate_data(self):
        shards = mod.shard(self.split_bytes, self.audit_bytes, 3)
        pairs = []
        for i, (split_bytes, _) in enumerate(shards):
            split = json.loads(split_bytes)
            rows = [dict(index=r["index"], name=r["name"], value=r["index"] * 2)
                    for r in split["rows"] if r["split"] == "holdout"]
            result = {"source_sha256": "source", "split_sha256": mod.digest(split_bytes),
                      "rdkit": "fixed", "platform": f"runner-{i}", "results": rows}
            pairs.append((split_bytes, mod.json_bytes(result)))
        merged = merge_mod.merge(self.split_bytes, pairs, "fixed")
        self.assertEqual(merged["split_sha256"], mod.digest(self.split_bytes))
        self.assertEqual([r["value"] for r in merged["results"]], [0, 2, 4, 6, 8, 10])
        self.assertEqual(len(merged["shard_provenance"]), 3)
        broken = list(pairs)
        record = json.loads(broken[0][1])
        record["results"].pop()
        broken[0] = (broken[0][0], mod.json_bytes(record))
        with self.assertRaises(ValueError):
            merge_mod.merge(self.split_bytes, broken, "fixed")
        with self.assertRaises(ValueError):
            merge_mod.merge(self.split_bytes, [pairs[0], pairs[0], pairs[2]], "fixed")

    def test_merge_rejects_different_settings_and_wrong_split_hash(self):
        pairs = []
        for split_bytes, _ in mod.shard(self.split_bytes, self.audit_bytes, 3):
            split = json.loads(split_bytes)
            rows = [dict(index=r["index"], name=r["name"]) for r in split["rows"] if r["split"] == "holdout"]
            pairs.append((split_bytes, mod.json_bytes({"source_sha256": "source", "split_sha256": mod.digest(split_bytes), "seed": 42, "platform": "linux", "results": rows})))
        changed = json.loads(pairs[1][1])
        changed["seed"] = 43
        with self.assertRaises(ValueError):
            merge_mod.merge(self.split_bytes, [pairs[0], (pairs[1][0], mod.json_bytes(changed)), pairs[2]], "fixed")
        changed["seed"] = 42
        changed["split_sha256"] = "wrong"
        with self.assertRaises(ValueError):
            merge_mod.merge(self.split_bytes, [pairs[0], (pairs[1][0], mod.json_bytes(changed)), pairs[2]], "fixed")
        changed["split_sha256"] = mod.digest(pairs[1][0])
        changed["platform"] = "macOS-arm64"
        with self.assertRaises(ValueError):
            merge_mod.merge(self.split_bytes, [pairs[0], (pairs[1][0], mod.json_bytes(changed)), pairs[2]], "fixed")

    def test_timed_rows_merge_with_per_shard_provenance(self):
        pairs = []
        for i, (split_bytes, _) in enumerate(mod.shard(self.split_bytes, self.audit_bytes, 3)):
            split = json.loads(split_bytes)
            rows = [dict(index=r["index"], name=r["name"]) for r in split["rows"] if r["split"] == "holdout"]
            data = {"source_sha256": "source", "seconds": 0.2, "platform": f"linux-{i}", "results": rows}
            pairs.append((split_bytes, mod.json_bytes(data)))
        merged = merge_mod.merge(self.split_bytes, pairs, "time")
        self.assertEqual(len(merged["results"]), 6)
        self.assertEqual([r["platform"] for r in merged["shard_provenance"]], ["linux-0", "linux-1", "linux-2"])
        expected = sorted(range(6), key=lambda i: (hashlib.sha256(f"record-{i}".encode()).digest(), i))
        self.assertEqual([r["index"] for r in merged["results"]], expected)

    def test_output_cannot_alias_parent_or_shard(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            parent = directory / 'parent.json'
            shard = directory / 'split-0.json'
            parent.write_text('parent evidence')
            shard.write_text('shard evidence')
            for source in (parent, shard):
                for kind in ('same', 'hardlink', 'symlink'):
                    alias = directory / f'output-{source.stem}-{kind}.json'
                    if kind == 'same':
                        alias = source
                    elif kind == 'hardlink':
                        os.link(source, alias)
                    else:
                        alias.symlink_to(source)
                    result = subprocess.run([sys.executable, str(MODULE.with_name('merge_cod_holdout_shards.py')),
                                             str(parent), '--kind', 'fixed', '--shards-dir', str(directory),
                                             '--shards', '1', '--output', str(alias)], capture_output=True, text=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('output must be distinct', result.stderr)
                    self.assertEqual(source.read_text(), 'parent evidence' if source == parent else 'shard evidence')

    def test_splitter_outputs_cannot_alias_parent_audit_or_each_other(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            parent, audit = directory / 'parent.json', directory / 'audit.json'
            parent.write_text('parent evidence')
            audit.write_text('audit evidence')
            output = directory / 'split-0.json'
            for source in (parent, audit):
                os.link(source, output)
                result = subprocess.run([sys.executable, str(MODULE), str(parent), str(audit),
                                         '--shards', '1', '--output-dir', str(directory)], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('distinct files', result.stderr)
                output.unlink()
            output.write_text('output evidence')
            os.link(output, directory / 'audit-0.json')
            result = subprocess.run([sys.executable, str(MODULE), str(parent), str(audit),
                                     '--shards', '1', '--output-dir', str(directory)], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(output.read_text(), 'output evidence')


if __name__ == "__main__":
    unittest.main()
