"""Shard LCOV merging sums hits per line and enforces the merged floor."""

import tempfile
import unittest
from pathlib import Path

from scripts.checks.merge_lcov import main, merge, parse_lcov, render_lcov, totals

SHARD_A = """TN:
SF:/repo/crates/a/src/lib.rs
DA:1,3
DA:2,0
DA:3,0
LF:3
LH:1
end_of_record
"""

SHARD_B = """TN:
SF:/repo/crates/a/src/lib.rs
DA:1,0
DA:2,5
DA:3,0
LF:3
LH:1
end_of_record
"""


class MergeLcovTests(unittest.TestCase):
    def test_line_covered_by_any_shard_is_covered(self):
        merged = merge([parse_lcov(SHARD_A), parse_lcov(SHARD_B)])
        self.assertEqual(merged["/repo/crates/a/src/lib.rs"], {1: 3, 2: 5, 3: 0})
        self.assertEqual(totals(merged), (3, 2))

    def test_round_trip_keeps_counts(self):
        merged = merge([parse_lcov(SHARD_A)])
        self.assertEqual(parse_lcov(render_lcov(merged)), merged)

    def test_floor_is_enforced_on_merged_report(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "a.info").write_text(SHARD_A)
            (root / "b.info").write_text(SHARD_B)
            out = root / "lcov.info"
            reports = [str(root / "a.info"), str(root / "b.info")]
            # 2 of 3 lines are covered once both shards are merged (66.67%).
            self.assertEqual(main([*reports, "--output", str(out), "--fail-under-lines", "66"]), 0)
            self.assertEqual(main([*reports, "--output", str(out), "--fail-under-lines", "67"]), 1)
            # A single shard alone covers only 1 of 3 lines.
            self.assertEqual(main([reports[0], "--output", str(out), "--fail-under-lines", "34"]), 1)

    def test_a_group_has_its_own_floor(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            report = SHARD_A + SHARD_B + "SF:/repo/port/x.rs\nDA:1,1\nDA:2,0\nend_of_record\n"
            (root / "a.info").write_text(report)
            args = [str(root / "a.info"), "--output", str(root / "lcov.info"), "--root", "/repo"]
            # port/ covers 50%, everything else 66.67%.
            ok = ["--fail-under-lines", "66", "--group-floor", "port/=50"]
            self.assertEqual(main([*args, *ok]), 0)
            self.assertEqual(main([*args, "--fail-under-lines", "66", "--group-floor", "port/=51"]), 1)
            self.assertEqual(main([*args, "--fail-under-lines", "67", "--group-floor", "port/=50"]), 1)
            self.assertEqual(main([*args, "--group-floor", "missing/=1"]), 1)


if __name__ == "__main__":
    unittest.main()
