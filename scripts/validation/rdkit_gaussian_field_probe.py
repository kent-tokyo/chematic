#!/usr/bin/env python3
"""Compare aggregate Gaussian torsion contributions using a pinned private ABI.

The C++ object layouts and raw pointers are version-specific. The probe does
not call destructors on Python-owned memory and must run in a disposable process.
"""
import argparse
import ctypes as c
import gzip
import hashlib
import json
import math
import platform
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
import rdkit_gaussian_cartesian_probe as abi

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'benchmarks/2026-12-05-gaussian-torsion-patterns'
INPUTS = [DATA / 'original.json.gz', DATA / 'followup.json.gz']


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shim', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdBase.rdkitVersion != '2026.09.3':
        raise SystemExit('Requires macOS arm64 and RDKit 2026.09.3')
    library = Path(rdkit.__file__).resolve().parent / '.dylibs/libRDKitForceFieldHelpers.1.dylib'
    if digest(library) != abi.LIB_HASH or c.sizeof(abi.Param) != 88 or c.sizeof(abi.Obj) != 40:
        raise SystemExit('Unrecognized library hash or ABI layout')
    RDLogger.DisableLog('rdApp.*')
    lib = c.CDLL(str(library))
    ctor = getattr(lib, '_ZN11ForceFields9CrystalFF28GaussianTorsionAngleContribsC1EPNS_10ForceFieldE')
    ctor.argtypes, ctor.restype = [c.c_void_p, c.c_void_p], None
    energy = getattr(lib, '_ZNK11ForceFields9CrystalFF28GaussianTorsionAngleContribs9getEnergyEPd')
    grad = getattr(lib, '_ZNK11ForceFields9CrystalFF28GaussianTorsionAngleContribs7getGradEPdS2_')
    ptr = c.POINTER(c.c_double)
    energy.argtypes, energy.restype = [c.c_void_p, ptr], c.c_double
    grad.argtypes, grad.restype = [c.c_void_p, ptr, ptr], None
    shim = c.CDLL(str(args.shim))
    shim.evaluate.argtypes, shim.evaluate.restype = [c.c_size_t, ptr, ptr, ptr, c.c_double, ptr], None
    cache = {}

    def table(term):
        key = tuple(tuple(term[k]) for k in ('heights', 'positions', 'widths'))
        if key not in cache:
            n = len(key[0])
            arrays = [(c.c_double * n)(*v) for v in key]
            es, gs = (c.c_double * 180)(), (c.c_double * 180)()
            for i in range(180):
                out = (c.c_double * 2)()
                shim.evaluate(n, *arrays, i * math.pi / 179, out)
                es[i], gs[i] = out[0], out[1]
            cache[key] = es, gs
        return cache[key]

    def calculate(points, terms, scale):
        def wrap(array):
            start = c.addressof(array)
            return abi.Vec(start, start + c.sizeof(array), start + c.sizeof(array))
        params = []
        for term in terms:
            es, gs = table(term)
            params.append(abi.Param(*term['atomIndices'], wrap(es), wrap(gs), scale))
        entries = (abi.Param * len(params))(*params)
        owner = (c.c_uint64 * 128)()
        c.cast(owner, c.POINTER(c.c_uint))[0] = 3
        obj = abi.Obj()
        ctor(c.byref(obj), c.byref(owner))
        if obj.owner != c.addressof(owner) or obj.begin:
            raise ValueError('unexpected object layout')
        obj.begin = c.addressof(entries)
        obj.end = obj.begin + c.sizeof(entries)
        obj.cap = obj.end
        xyz = (c.c_double * (3 * len(points)))(*(v for point in points for v in point))
        gradient = (c.c_double * len(xyz))()
        e = energy(c.byref(obj), xyz)
        grad(c.byref(obj), xyz, gradient)
        if not all(math.isfinite(x) for x in [e, *gradient]):
            raise ValueError('non-finite wheel output')
        return e, [list(gradient[3*i:3*i+3]) for i in range(len(points))]

    # Ensure the object layout, aggregation and scaling agree with two
    # independently evaluated single terms before processing molecular data.
    base = {'atomIndices': [0, 1, 2, 3], 'heights': [.149, .782],
            'positions': [1.113, 3.142], 'widths': [.624, .225]}
    points = [[1., 0., 0.], [0., 0., 0.], [0., 1., 0.], [0., 1., 1.]]
    single = calculate(points, [base], 1.0)
    pair = calculate(points, [base, base], 0.05)
    if abs(single[0] - 2.4422460735391995) > 1e-12 or abs(pair[0] - .1 * single[0]) > 1e-12:
        raise ValueError('wheel aggregation preflight failed')
    if any(abs(pair[1][i][j] - .1 * single[1][i][j]) > 1e-12 for i in range(4) for j in range(3)):
        raise ValueError('wheel gradient aggregation preflight failed')

    source_rows = []
    for path in INPUTS:
        with gzip.open(path, 'rt') as f:
            source_rows.extend(dict(row, sample=path.name) for row in json.load(f)['rows'])
    selected = {'regular': [], 'small': [], 'macro': []}
    limits = {'regular': 10, 'small': 10, 'macro': 12}
    for row in source_rows:
        terms = row['modes'][3]['rdkit']
        for category, predicate in [('regular', lambda i: i < 365),
                                    ('small', lambda i: 365 <= i < 466),
                                    ('macro', lambda i: i >= 466)]:
            if len(selected[category]) < limits[category] and any(predicate(t['torsionIndex']) for t in terms):
                selected[category].append(row)
    if any(len(selected[k]) != count for k, count in limits.items()):
        raise ValueError('insufficient selected molecules')
    rows, failures = [], []
    for category, cases in selected.items():
        for row in cases:
            for seed in (7, 42):
                mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
                params = AllChem.ETKDGv3()
                params.randomSeed = seed
                params.useExpTorsionAnglePrefs = False
                params.useBasicKnowledge = False
                if AllChem.EmbedMolecule(mol, params) != 0:
                    failures.append({'category': category, 'sample': row['sample'], 'index': row['index'], 'seed': seed})
                    continue
                points = mol.GetConformer().GetPositions().tolist()
                terms = row['modes'][3]['rdkit']
                outcomes = []
                for scale in (1.0, 0.05):
                    e, g = calculate(points, terms, scale)
                    outcomes.append({'scale': scale, 'energy': e, 'gradient': g})
                rows.append({'category': category, 'sample': row['sample'], 'index': row['index'],
                             'smiles': row['smiles'], 'seed': seed, 'terms': terms,
                             'coordinates': points, 'outcomes': outcomes})
    result = {'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
              'library_sha256': abi.LIB_HASH, 'inputs_sha256': {p.name: digest(p) for p in INPUTS},
              'script_sha256': digest(Path(__file__)), 'rows': rows, 'embedding_failures': failures}
    args.output.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n')
    print(2 * len(rows), 'aggregate wheel evaluations;', len(failures), 'RDKit embedding failures')


if __name__ == '__main__':
    main()
