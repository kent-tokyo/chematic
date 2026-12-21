"""The timing comparison must reject differing chemical output."""
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "benchmark_native_3d_sdf.py"


def make_probe(path, output):
    path.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        f"print({output!r})\n"
        "print('count=1 median_ms=1 p95_ms=1 total_ms=1', file=sys.stderr)\n",
        encoding="utf-8",
    )
    path.chmod(0o755)


def test_alternates_order_and_rejects_different_outputs(tmp_path):
    corpus = tmp_path / "input.sdf"
    corpus.write_text("record", encoding="utf-8")
    baseline, candidate = tmp_path / "base", tmp_path / "candidate"
    make_probe(baseline, "C")
    make_probe(candidate, "C")
    command = [sys.executable, str(SCRIPT), str(corpus), "--baseline", str(baseline),
               "--candidate", str(candidate), "--rounds", "2"]
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    payload = json.loads(result.stdout)
    assert [row["build"] for row in payload["samples"]] == [
        "baseline", "candidate", "candidate", "baseline"
    ]
    make_probe(candidate, "O")
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    assert result.returncode != 0
    assert "different conversion output" in result.stderr
