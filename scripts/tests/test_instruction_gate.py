import unittest

from scripts.benchmarks.instruction_gate import verdict


class Verdict(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual(verdict(1000, 900), "ok")
        self.assertEqual(verdict(1000, 1019), "ok")
        self.assertEqual(verdict(1000, 1020), "warn")
        self.assertEqual(verdict(1000, 1049), "warn")
        self.assertEqual(verdict(1000, 1050), "FAIL")


if __name__ == "__main__":
    unittest.main()
