import unittest

from check_compat_3d_parity import compare_steps


class ParityTests(unittest.TestCase):
    def test_one_sided_refusal_in_either_direction(self):
        for step in ("rdShapeAlign.AlignMol", "UFFOptimizeMoleculeConfs",
                     "MMFFOptimizeMoleculeConfs"):
            skipped = {"embed": 0}
            completed = {"embed": 0, step: 1}
            for expected, got in ((skipped, completed), (completed, skipped)):
                with self.subTest(step=step, expected=expected):
                    self.assertEqual(compare_steps(expected, got), {"embed": 0.0, step: "missing"})

    def test_shared_steps_keep_numeric_differences(self):
        self.assertEqual(compare_steps({"embed": 0, "CalcRMS": 2.0},
                                       {"embed": 0, "CalcRMS": 2.5}),
                         {"embed": 0.0, "CalcRMS": 0.25})
