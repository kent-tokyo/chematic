"""Shared numerical comparison and standalone validation script imports."""

from pathlib import Path
import subprocess
import sys

import pytest

np = pytest.importorskip("numpy")

from scripts.validation.format_comparison import close

ROOT = Path(__file__).resolve().parents[2]
FORMATS = [
    "xsf_files", "gamess_outputs", "jaguar_outputs", "pwscf_outputs",
    "castep_outputs", "adf_outputs", "cssr_files", "shelx_files",
    "molpro_outputs", "qchem_outputs", "nwchem_outputs",
]


def test_close_preserves_shape_tolerance_and_nonfinite_behavior():
    assert close([[0, 1], [2, 3]], [[0, 1], [2, 3.25]], 0.25)
    assert not close([1, 2], [[1, 2]], 0)
    assert not close([1], [1.25], 0.249)
    assert close([], [], 0)
    assert not close([np.nan], [np.nan], 1)
    with np.errstate(invalid="ignore"):
        assert not close([np.inf], [np.inf], 1)
    assert not close([1], [1], -1)


@pytest.mark.parametrize("name", FORMATS)
def test_format_script_imports_when_run_from_another_directory(tmp_path, name):
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "validation" / f"{name}.py"), "--help"],
        cwd=tmp_path, text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("name", FORMATS)
def test_format_script_supports_package_import(name):
    from importlib import import_module

    assert import_module(f"scripts.validation.{name}").close is close
