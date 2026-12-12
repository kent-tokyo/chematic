import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_million_morgan.py'


@pytest.mark.parametrize('bad', ['1\t\n', '1\txyz\n', '-1\t' + 'a'*64 + '\n', 'ERROR\t\n'])
def test_identical_invalid_rows_do_not_count_as_agreement(tmp_path, bad):
    left, right = tmp_path / 'left', tmp_path / 'right'
    left.write_text(bad)
    right.write_text(bad)
    result = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'row 1' in result.stderr


def test_valid_records_and_errors_remain_distinct(tmp_path):
    left, right = tmp_path / 'left', tmp_path / 'right'
    left.write_text('1\t' + 'a'*64 + '\nERROR\tParseError\n')
    right.write_text('1\t' + 'a'*64 + '\nERROR\tValueError\n')
    result = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True, check=True)
    counts = json.loads(result.stdout)['counts']
    assert counts['agree'] == 1 and counts['both_error'] == 1
