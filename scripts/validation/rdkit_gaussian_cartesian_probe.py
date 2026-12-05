#!/usr/bin/env python3
"""Private macOS wheel-ABI probe for Gaussian torsion Cartesian energy/gradient.

Constructs fake C++ objects and intentionally never calls their destructors.
Run only in a disposable process with the exact pinned wheel and shim; this is
not a supported RDKit API and has no ABI portability guarantee.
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

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'benchmarks/2026-12-05-gaussian-torsion-patterns'
INPUTS = [DATA / 'original.json.gz', DATA / 'followup.json.gz']
LIB_HASH = 'a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Vec(c.Structure):
    _fields_ = [('begin', c.c_void_p), ('end', c.c_void_p), ('cap', c.c_void_p)]


class Param(c.Structure):
    _fields_ = [('i', c.c_size_t), ('j', c.c_size_t), ('k', c.c_size_t), ('l', c.c_size_t),
                ('energies', Vec), ('gradients', Vec), ('scaling', c.c_double)]


class Obj(c.Structure):
    _fields_ = [('vptr', c.c_void_p), ('owner', c.c_void_p), ('begin', c.c_void_p),
                ('end', c.c_void_p), ('cap', c.c_void_p)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--shim', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdBase.rdkitVersion != '2026.09.3':
        raise SystemExit('Requires macOS arm64 and RDKit 2026.09.3')
    library = Path(rdkit.__file__).resolve().parent / '.dylibs/libRDKitForceFieldHelpers.1.dylib'
    if digest(library) != LIB_HASH or c.sizeof(Param) != 88 or c.sizeof(Obj) != 40:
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
            values = [(c.c_double * n)(*v) for v in key]
            es, gs = (c.c_double * 180)(), (c.c_double * 180)()
            for i in range(180):
                out = (c.c_double * 2)()
                shim.evaluate(n, *values, i * math.pi / 179, out)
                es[i], gs[i] = out[0], out[1]
            cache[key] = (es, gs)
        return cache[key]

    def calculate(points, term):
        es, gs = table(term)
        def wrap(a):
            start = c.addressof(a)
            return Vec(start, start + c.sizeof(a), start + c.sizeof(a))
        terms = (Param * 1)(Param(0, 1, 2, 3, wrap(es), wrap(gs), 1.0))
        owner = (c.c_uint64 * 128)()
        c.cast(owner, c.POINTER(c.c_uint))[0] = 3
        obj = Obj()
        ctor(c.byref(obj), c.byref(owner))
        if obj.owner != c.addressof(owner) or obj.begin:
            raise ValueError('unexpected object layout')
        obj.begin = c.addressof(terms)
        obj.end = obj.begin + c.sizeof(terms)
        obj.cap = obj.end
        coords = (c.c_double * 12)(*(x for point in points for x in point))
        gradient = (c.c_double * 12)()
        e = energy(c.byref(obj), coords)
        grad(c.byref(obj), coords, gradient)
        if not all(math.isfinite(x) for x in [e, *gradient]):
            raise ValueError('non-finite wheel output')
        return e, [list(gradient[3*i:3*i+3]) for i in range(4)]

    # Orthogonal preflight checks the constructed object and both ABI calls.
    check_term = {'heights': [0.149, 0.782], 'positions': [1.113, 3.142], 'widths': [0.624, 0.225]}
    check = [[1., 0., 0.], [0., 0., 0.], [0., 1., 0.], [0., 1., 1.]]
    e, g = calculate(check, check_term)
    if abs(e - 2.4422460735391995) > 1e-12:
        raise ValueError('wheel energy preflight failed')
    for atom in range(4):
        for axis in range(3):
            h = 1e-6
            a, b = [x[:] for x in check], [x[:] for x in check]
            a[atom][axis] += h
            b[atom][axis] -= h
            finite = (calculate(a, check_term)[0] - calculate(b, check_term)[0]) / (2*h)
            if abs(finite - g[atom][axis]) > 1e-6:
                raise ValueError('wheel gradient preflight failed')

    source_rows = []
    for source_path in INPUTS:
        with gzip.open(source_path, 'rt') as f:
            for row in json.load(f)['rows']:
                source_rows.append(dict(row, sample=source_path.name))
    selected = {'regular': [], 'small': [], 'macro': []}
    limits = {'regular': 20, 'small': 20, 'macro': 12}
    for row in source_rows:
        terms = row['modes'][3]['rdkit']
        for category, predicate in (
            ('regular', lambda i: i < 365),
            ('small', lambda i: 365 <= i < 466),
            ('macro', lambda i: i >= 466),
        ):
            if len(selected[category]) >= limits[category]:
                continue
            matching = next((t for t in terms if predicate(t['torsionIndex'])), None)
            if matching:
                selected[category].append((row, matching))
    if any(len(items) != limits[category] for category, items in selected.items()):
        raise ValueError('could not select the requested molecules per category')
    rows, failures = [], []
    for category, items in selected.items():
        for row, term in items:
            for seed in (7, 42, 99):
                mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
                params = AllChem.ETKDGv3()
                params.randomSeed = seed
                params.useExpTorsionAnglePrefs = False
                params.useBasicKnowledge = False
                if AllChem.EmbedMolecule(mol, params) != 0:
                    failures.append({'category': category, 'index': row['index'], 'seed': seed})
                    continue
                xyz = mol.GetConformer().GetPositions()
                points = [xyz[i].tolist() for i in term['atomIndices']]
                e, gradient = calculate(points, term)
                rows.append({'category': category, 'index': row['index'], 'smiles': row['smiles'],
                             'sample': row['sample'], 'seed': seed, 'term': term, 'points': points,
                             'energy': e, 'gradient': gradient})
    # Probe the reference's small-sine guard at nearly planar torsions.
    for angle in (0., 1e-8, 1e-6, .01, math.pi - .01, math.pi - 1e-6, math.pi - 1e-8, math.pi):
        points = [[1., 0., 0.], [0., 0., 0.], [0., 1., 0.],
                  [math.cos(angle), 1., math.sin(angle)]]
        e, gradient = calculate(points, check_term)
        rows.append({'category': 'synthetic', 'angle': angle, 'term': check_term,
                     'points': points, 'energy': e, 'gradient': gradient})
    result = {'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
              'library_sha256': LIB_HASH, 'source_sha256': {p.name: digest(p) for p in INPUTS},
              'script_sha256': digest(Path(__file__)), 'rows': rows, 'embedding_failures': failures}
    args.output.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n')
    print(len(rows), 'wheel evaluations;', len(failures), 'RDKit DG failures')


if __name__ == '__main__':
    main()
