from __future__ import annotations

import importlib.util
import subprocess
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location('filter_semver_baseline', ROOT / 'scripts/release/filter_semver_baseline.py')
assert SPEC and SPEC.loader
module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(module)


class BaselineTests(unittest.TestCase):
    def test_reads_names_from_manifests_even_if_directory_differs(self):
        def output(args, **kwargs):
            if args[1] == 'ls-tree':
                return 'crates/renamed/Cargo.toml\ncrates/renamed/src/lib.rs\n'
            return '[package]\nname = "old-name"\nversion = "1.0.0"\n'
        with patch.object(module.subprocess, 'run'), patch.object(module.subprocess, 'check_output', side_effect=output):
            self.assertEqual(module.baseline_packages('tag'), {'old-name'})

    def test_missing_baseline_is_not_treated_as_all_new(self):
        with patch.object(module.subprocess, 'run', side_effect=subprocess.CalledProcessError(1, ['git'])):
            with self.assertRaises(subprocess.CalledProcessError):
                module.baseline_packages('missing')


if __name__ == '__main__':
    unittest.main()
