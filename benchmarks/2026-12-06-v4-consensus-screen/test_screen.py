"""Synthetic controls for deterministic consensus choices."""
import unittest
from screen import choose


class SelectionTests(unittest.TestCase):
    def test_empty_and_one(self):
        self.assertEqual(choose([], {}, {}), {})
        self.assertEqual(set(choose([3], {3: -1}, {}).values()), {3})

    def test_mode_and_medoid_can_differ_from_energy(self):
        energies = {0: -3, 1: -2, 2: -1}
        distances = {(0, 1): 2., (1, 0): 2., (0, 2): 2., (2, 0): 2.,
                     (1, 2): .1, (2, 1): .1}
        selected = choose([0, 1, 2], energies, distances)
        self.assertEqual(selected['energy'], 0)
        self.assertEqual(selected['medoid'], 1)
        self.assertEqual(selected['mode_0.5'], 1)
        self.assertEqual(selected['mode_1.0'], 1)

    def test_ties_are_deterministic_and_threshold_is_strict(self):
        energies = {0: 0., 1: 0.}
        distances = {(0, 1): .5, (1, 0): .5}
        selected = choose([0, 1], energies, distances)
        self.assertTrue(all(i == 0 for i in selected.values()))
        energies[1] = -1.
        self.assertEqual(choose([0, 1], energies, distances)['mode_0.5'], 1)
        # Two neighbors at exactly 0.5 must not turn candidate 1 into a mode.
        energies = {0: 0., 1: 1., 2: 2.}
        distances = {(0, 1): .5, (1, 0): .5, (1, 2): .5, (2, 1): .5,
                     (0, 2): 2., (2, 0): 2.}
        self.assertEqual(choose([0, 1, 2], energies, distances)['mode_0.5'], 0)


if __name__ == '__main__':
    unittest.main()
