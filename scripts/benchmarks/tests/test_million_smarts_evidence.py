import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_million_smarts.py'


@pytest.mark.parametrize('bad', ['-1\t' + '0'*25 + '\n', '1\t' + '-' + '0'*24 + '\n', '1\t' + 'z'*25 + '\n', 'ERROR\t\n'])
def test_rejects_invalid_evidence_even_when_other_arm_failed(tmp_path, bad):
    left, right = tmp_path / 'left', tmp_path / 'right'
    left.write_text('ERROR\tParseError\n')
    right.write_text(bad)
    run = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True)
    assert run.returncode != 0
    assert 'row 1' in run.stderr


def test_valid_masks_are_counted(tmp_path):
    left, right = tmp_path / 'left', tmp_path / 'right'
    left.write_text('1\t' + '0'*25 + '\n')
    right.write_text('1\t' + '0'*24 + '1\n')
    run = subprocess.run([sys.executable, str(SCRIPT), str(left), str(right)], capture_output=True, text=True, check=True)
    result = json.loads(run.stdout)
    assert result['counts']['mask_difference'] == 1 and result['different_query_results'] == 1
