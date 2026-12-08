"""Check that optional binding features do not pull in each other."""
from pathlib import Path
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[2]


class OptionalBindingFeaturesTest(unittest.TestCase):
    def test_dependency_matrix(self):
        for package in ('chematic-py', 'chematic-wasm'):
            for features, expected in (
                (None, set()),
                ('surface', {'chematic-surface'}),
                ('trajectory', {'chematic-trajectory'}),
                ('surface,trajectory', {'chematic-surface', 'chematic-trajectory'}),
            ):
                with self.subTest(package=package, features=features):
                    args = ['cargo', 'tree', '-p', package, '--edges', 'normal',
                            '--no-default-features', '--locked', '--prefix', 'none']
                    if features:
                        args += ['--features', features]
                    tree = subprocess.check_output(args, cwd=ROOT, text=True)
                    actual = {line.split()[0] for line in tree.splitlines()}
                    self.assertEqual(actual & {'chematic-surface', 'chematic-trajectory'}, expected)


if __name__ == '__main__':
    unittest.main()
