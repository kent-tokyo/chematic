import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_million_tpsa.py'


@pytest.mark.parametrize('bad', ['1\tNaN\n', '1\tinf\n', '1\t-0.1\n', '-1\t10\n', 'ERROR\t\n'])
def test_malformed_rows_cannot_count_as_agreement(tmp_path, bad):
    left, right = tmp_path / 'a', tmp_path / 'b'
    left.write_text(bad)
    right.write_text(bad)
    run = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True)
    assert run.returncode != 0 and 'row 1' in run.stderr


def test_valid_and_error_rows_remain_distinct(tmp_path):
    left, right = tmp_path / 'a', tmp_path / 'b'
    left.write_text('1\t20.5\nERROR\tValueError\n')
    right.write_text('1\t20.5\nERROR\tParseError\n')
    run = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True, check=True)
    counts = json.loads(run.stdout)['counts']
    assert counts['agree'] == 1 and counts['both_error'] == 1


def test_empty_files_are_not_comparison_evidence(tmp_path):
    left, right = tmp_path / 'a', tmp_path / 'b'
    left.write_text('')
    right.write_text('')
    run = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True)
    assert run.returncode != 0 and 'no rows' in run.stderr
