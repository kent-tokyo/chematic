"""Ensure standalone evidence scripts share exact-byte file digests."""

import hashlib
import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    ("scripts/checks/check_browser_rdkit_ecfp4_parity.py", "sha256"),
    ("scripts/checks/check_python_smarts_parity_310k.py", "sha256"),
    ("scripts/checks/check_trust_holdouts.py", "sha"),
    ("scripts/checks/evidence/check_standardization_source_evidence.py", "digest"),
    ("scripts/checks/evidence/check_mmff94_published_quality_evidence.py", "digest"),
    ("scripts/checks/evidence/check_v122_artifact_consistency.py", "digest"),
    ("scripts/checks/evidence/check_indigo_workflow_evidence.py", "sha256"),
    ("scripts/validation/score_trust_holdouts.py", "sha"),
    ("scripts/validation/verify_published_benchmark_wheels.py", "digest"),
    ("scripts/validation/summarize_rdkit_native_rebaseline.py", "digest"),
]


@pytest.mark.parametrize("script,name", SCRIPTS)
def test_standalone_script_hashes_exact_bytes(tmp_path, script, name):
    if script.endswith(("check_python_smarts_parity_310k.py", "score_trust_holdouts.py")):
        for dependency in ("chematic", "rdkit"):
            if importlib.util.find_spec(dependency) is None:
                pytest.skip(f"optional dependency {dependency} is unavailable")
    payload = b"first\r\nsecond\n\x00\xff"
    path = tmp_path / "input"
    path.write_bytes(payload)
    code = (
        "import runpy, sys; from pathlib import Path; "
        "ns = runpy.run_path(sys.argv[1]); "
        "print(ns[sys.argv[2]](Path(sys.argv[3])))"
    )
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    result = subprocess.run(
        [sys.executable, "-c", code, str(ROOT / script), name, str(path)],
        cwd=tmp_path, env=env, text=True, capture_output=True, check=True,
    )
    assert result.stdout.strip() == hashlib.sha256(payload).hexdigest()
