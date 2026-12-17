import tempfile
import unittest
from pathlib import Path

from scripts.release import check_names_cjk_dist as m


class CheckDistTest(unittest.TestCase):
    def test_exact_wheel_passes(self):
        v = m.package_version()
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / m.wheel_name(v)).write_bytes(b"")
            self.assertEqual(m.check_dist(Path(d), v), [])

    def test_missing_or_extra_files_fail(self):
        v = m.package_version()
        with tempfile.TemporaryDirectory() as d:
            self.assertTrue(m.check_dist(Path(d), v))
            (Path(d) / m.wheel_name(v)).write_bytes(b"")
            (Path(d) / "chematic-1.0.0.tar.gz").write_bytes(b"")
            self.assertTrue(m.check_dist(Path(d), v))

    def test_version_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / m.wheel_name("0.0.1")).write_bytes(b"")
            self.assertTrue(any("pyproject" in e for e in m.check_dist(Path(d), "0.0.1")))

    def test_twelve_cjk_names_over_four_compounds(self):
        self.assertEqual(len(m.EXPECTED), 12)
        self.assertEqual(len(set(m.EXPECTED.values())), 4)


if __name__ == "__main__":
    unittest.main()
