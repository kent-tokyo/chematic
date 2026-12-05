#!/usr/bin/env python3
"""Isolated, pinned-wheel 4D initial-coordinate diagnostic; private ABI."""
import argparse
import ctypes
import gzip
import hashlib
import json
import platform
import sys
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WHEEL_SHA = '05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab'
CASES_SHA = 'c1ffc647af8a767d64d54ebd634223937e642bf8c1cf15ac8f2027c188dd72a9'
SOURCE_SHA = 'af0a31b3ebb3da57896de94b2af12ed55419386090ee403de57f6b39e90632c5'
MACRO_SHA = '220dcb78e66850f513288901176fcc9a17f0b607090d1716892d5c93373ab261'
MACRO_CASES_SHA = '1f0864329b4daed50b13df3020103427e50f30250f08308b410176df2d488f5c'
FILES = ('Chem/rdchem.so', 'Chem/rdDistGeom.so', '.dylibs/libRDKitDistGeometry.1.dylib',
         '.dylibs/libRDKitDistGeomHelpers.1.dylib', '.dylibs/libRDKitGraphMol.1.dylib',
         '.dylibs/libRDKitRDGeneral.1.dylib')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--shim', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cases_path = ROOT / 'benchmarks/2026-12-04-etkdg-macos-wheel-cases.json'
    macro_path = ROOT / 'benchmarks/2026-12-06-etkdg-stereo-trajectory/source-state.json.gz'
    macro_cases_path = ROOT / 'benchmarks/2026-12-06-etkdg-stereo-trajectory/cases.json'
    raw = gzip.decompress((HERE / 'source-state.json.gz').read_bytes())
    macro_raw = gzip.decompress(macro_path.read_bytes())
    if (platform.system() != 'Darwin' or platform.machine() != 'arm64' or
            rdkit.__version__ != '2026.09.3' or sys.version_info[:2] != (3, 12) or
            sha(args.wheel.read_bytes()) != WHEEL_SHA or sha(cases_path.read_bytes()) != CASES_SHA or
            sha(raw) != SOURCE_SHA or sha(macro_raw) != MACRO_SHA or
            sha(macro_cases_path.read_bytes()) != MACRO_CASES_SHA):
        parser.error('platform, version or fixed input hash mismatch')
    root = Path(rdkit.__file__).parent
    with zipfile.ZipFile(args.wheel) as wheel:
        for name in FILES:
            if sha(wheel.read('rdkit/' + name)) != sha((root / name).read_bytes()):
                parser.error('installed native wheel file mismatch: ' + name)
    data = json.loads(raw)
    cases = json.loads(cases_path.read_bytes())['arms']['chematic']['cases']
    if len(data) != 492 or len(cases) != 492 or [r['index'] for r in data] != [r['index'] for r in cases]:
        parser.error('case identities or count do not match')
    smiles = {r['index']: r['smiles'] for r in cases}
    macro_smiles = {r['index']: r['smiles'] for r in json.loads(macro_cases_path.read_bytes())['rows']}
    macro = json.loads(macro_raw)
    if [r['index'] for r in macro] != [8, 339]:
        parser.error('macrocycle identities do not match')
    library = ctypes.CDLL(str(args.shim))
    function = library.initial4
    dbl = ctypes.POINTER(ctypes.c_double)
    function.argtypes = [ctypes.c_char_p, dbl, ctypes.c_uint, ctypes.c_int, dbl, dbl]
    function.restype = ctypes.c_int
    dylib = str(root / '.dylibs/libRDKitDistGeometry.1.dylib').encode()
    rows = []
    counts = Counter()
    RDLogger.DisableLog('rdApp.*')
    for group, entries, names in (('druglike', data, smiles), ('macrocycles', macro, macro_smiles)):
        for row in entries:
            if group == 'druglike' and row['status'] == 'no_chiral_sets':
                counts['druglike_no_source_chiral_sets'] += 1
                continue
            n = row['n']
            bounds = np.asarray(row['bounds'], dtype=np.float64).reshape(n, n)
            native = np.zeros((n, 4), dtype=np.float64)
            sampled = np.zeros(n * (n + 1) // 2, dtype=np.float64)
            status = function(dylib, bounds.ctypes.data_as(dbl), n, 42,
                              native.ctypes.data_as(dbl), sampled.ctypes.data_as(dbl))
            if status not in (0, 1):
                raise RuntimeError('native adapter failed with status ' + str(status))
            expected_ok = group == 'macrocycles' or row['status'] == 'ok'
            mol = Chem.AddHs(Chem.MolFromSmiles(names[row['index']]))
            if mol.GetNumAtoms() != n:
                raise ValueError('atom count mismatch')
            public_bounds = rdDistGeom.GetMoleculeBoundsMatrix(mol, useMacrocycle14config=True)
            entry = {'group': group, 'index': row['index'], 'n': n,
                     'source_initial_ok': expected_ok, 'wheel_initial_ok': bool(status),
                     'bounds_max_abs_diff': float(np.max(np.abs(bounds - public_bounds)))}
            counts[group + '_considered'] += 1
            counts[group + '_source_ok'] += expected_ok
            counts[group + '_native_ok'] += bool(status)
            counts[group + '_status_agreement'] += bool(status) == expected_ok
            for use_given in (False, True):
                m = Chem.Mol(mol)
                options = AllChem.ETKDGv3()
                options.randomSeed = 42
                options.maxIterations = 1
                options.onlyInitialEmbedding = True
                if use_given:
                    options.SetBoundsMat(bounds)
                status_public = AllChem.EmbedMolecule(m, options)
                label = 'given_bounds' if use_given else 'public_bounds'
                entry[label + '_public_ok'] = status_public == 0
                counts[group + '_' + label + '_status_agreement'] += (status_public == 0) == expected_ok
                if status_public == 0 and status == 1:
                    entry[label + '_native_xyz_max_abs_diff'] = float(np.max(np.abs(m.GetConformer().GetPositions() - native[:, :3])))
            if expected_ok and status == 1:
                src = np.asarray(row['initial'], dtype=np.float64).reshape(n, 4)
                delta = np.abs(src - native)
                entry['source_native_xyz_max_abs_diff'] = float(np.max(delta[:, :3]))
                entry['source_native_fourth_max_abs_diff'] = float(np.max(delta[:, 3]))
            rows.append(entry)
    result = {'platform': platform.platform(), 'python': sys.version, 'numpy': np.__version__,
              'rdkit_version': rdkit.__version__, 'wheel_sha256': WHEEL_SHA,
              'shim_sha256': sha(args.shim.read_bytes()), 'shim_source_sha256': sha((HERE / 'wheel-shim.cpp').read_bytes()),
              'source_revision': '4defcb251ace0d17b454fd02fe27eb7729bef842',
              'source_patch_sha256': sha((HERE / 'source-diagnostic.patch').read_bytes()),
              'macro_cases_sha256': sha(macro_cases_path.read_bytes()),
              'source_state_sha256': SOURCE_SHA, 'macro_source_sha256': MACRO_SHA,
              'script_sha256': sha(Path(__file__).read_bytes()), 'cases_sha256': CASES_SHA,
              'counts': dict(sorted(counts.items())), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))
    for key in ('bounds_max_abs_diff', 'source_native_xyz_max_abs_diff', 'source_native_fourth_max_abs_diff',
                'given_bounds_native_xyz_max_abs_diff', 'public_bounds_native_xyz_max_abs_diff'):
        vals = [r[key] for r in rows if key in r]
        print(key, len(vals), max(vals, default=None))


if __name__ == '__main__':
    main()
