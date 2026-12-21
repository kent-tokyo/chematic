"""Timeout and output-safety checks for the native SDF differential tool."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[4]
SCRIPT = ROOT / "scripts/validation/isomer_truth/compare_native_sdf.py"
FIXTURE = ROOT / "crates/chematic-mol/tests/fixtures/cipvs-3d-coupled/VS246-orig.mol"


@unittest.skipUnless(os.name == "posix", "requires POSIX process groups")
class CompareNativeSdfTests(unittest.TestCase):
    def test_timeout_is_reported_and_output_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            corpus = directory / "sample.sdf"
            corpus.write_text(FIXTURE.read_text() + "$$$$\n")
            sleeping = directory / "sleeping-reader"
            sleeping.write_text("#!/bin/sh\nsleep 30\n")
            sleeping.chmod(0o755)
            report = directory / "report.jsonl"
            cmd = [sys.executable, str(SCRIPT), "--corpus", str(corpus),
                   "--baseline", str(sleeping), "--candidate", str(sleeping),
                   "--output", str(report), "--timeout", "0.2"]
            subprocess.run(cmd, check=True, capture_output=True, timeout=5)
            lines = [json.loads(line) for line in report.read_text().splitlines()]
            self.assertEqual(lines[1].get("status"), "timeout")
            previous = report.read_bytes()
            retry = subprocess.run(cmd, capture_output=True, timeout=5)
            self.assertNotEqual(retry.returncode, 0)
            self.assertEqual(report.read_bytes(), previous)


if __name__ == "__main__":
    unittest.main()
