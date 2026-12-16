"""Validate shared digest imports in independent validation scripts."""

import hashlib
import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    ('validate_gzmat_precision', 'digest', ('chematic', 'numpy', 'rdkit')),
    ('validate_dmol3', 'digest', ('chematic', 'ase')),
    ('validate_fhiaims', 'digest', ('chematic', 'ase', 'numpy')),
    ('validate_pdb_conect', 'sha', ('chematic', 'rdkit')),
    ('validate_pdb_selection', 'digest', ('chematic', 'rdkit')),
    ('validate_rdfile_records', 'digest', ('chematic', 'indigo', 'rdkit')),
    ('validate_mmcif_residues', 'digest', ('chematic',)),
    ('validate_rdkit_atom_environment', 'digest', ('chematic', 'rdkit')),
    ('validate_stereo_group_inversion', 'digest', ('chematic', 'rdkit')),
    ('validate_mmff_dielectric', 'sha', ('chematic', 'rdkit')),
]


@pytest.mark.parametrize('name,function,dependencies', SCRIPTS)
def test_direct_import_hashes_raw_bytes(tmp_path, name, function, dependencies):
    for dependency in dependencies:
        if importlib.util.find_spec(dependency) is None:
            pytest.skip(f'optional dependency {dependency} is unavailable')
    script = ROOT / 'scripts' / 'validation' / f'{name}.py'
    code = 'import runpy,sys; ns=runpy.run_path(sys.argv[1]); print(ns[sys.argv[2]](bytes.fromhex(sys.argv[3])))'
    payload = b'\x00\xff\r\nabcdef'
    result = subprocess.run([sys.executable, '-c', code, str(script), function, payload.hex()], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == hashlib.sha256(payload).hexdigest()
