"""Energy-window edge controls."""
import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location('energy_window', Path(__file__).with_name('energy-window.py'))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class EnergyWindowTests(unittest.TestCase):
    def test_empty_and_inclusive_boundary(self):
        self.assertEqual(module.filter_window([], {}, 1), [])
        energies = {4: -2.0, 1: -1.0, 0: -.99}
        self.assertEqual(module.filter_window([4, 1, 0], energies, 1), [4, 1])

    def test_zero_window_keeps_equal_energy_ties(self):
        energies = {0: -1., 1: -1., 2: -.5}
        self.assertEqual(module.filter_window([0, 1, 2], energies, 0), [0, 1])


if __name__ == '__main__':
    unittest.main()
