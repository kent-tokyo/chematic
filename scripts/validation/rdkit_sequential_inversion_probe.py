#!/usr/bin/env python3
"""Generate UFF inversion fixtures from the pinned macOS RDKit wheel.

This deliberately uses a private C++ ABI and a synthetic ForceField owner.
Run in a disposable process only. The objects intentionally leak rather than
calling C++ destructors on Python-owned memory. The pinned binary and strict
layout checks are not a guarantee of portability or ABI safety.
"""
import argparse
import ctypes as c
import hashlib
import json
import math
import platform
import random
from pathlib import Path

import rdkit
from rdkit import rdBase

LIB_HASH = '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdBase.rdkitVersion != '2026.09.3':
        raise SystemExit('Requires macOS arm64 and RDKit 2026.09.3')
    library = Path(rdkit.__file__).resolve().parent / '.dylibs/libRDKitForceField.1.dylib'
    if digest(library) != LIB_HASH:
        raise SystemExit('Reference force-field library hash differs')
    lib = c.CDLL(str(library))
    ctor = getattr(lib, '_ZN11ForceFields3UFF17InversionContribsC1EPNS_10ForceFieldE')
    ctor.argtypes, ctor.restype = [c.c_void_p, c.c_void_p], None
    add = getattr(lib, '_ZN11ForceFields3UFF17InversionContribs10addContribEjjjjibd')
    add.argtypes = [c.c_void_p, c.c_uint, c.c_uint, c.c_uint, c.c_uint, c.c_int, c.c_bool, c.c_double]
    add.restype = None
    ptr = c.POINTER(c.c_double)
    energy = getattr(lib, '_ZNK11ForceFields3UFF17InversionContribs9getEnergyEPd')
    energy.argtypes, energy.restype = [c.c_void_p, ptr], c.c_double
    gradient = getattr(lib, '_ZNK11ForceFields3UFF17InversionContribs7getGradEPdS2_')
    gradient.argtypes, gradient.restype = [c.c_void_p, ptr, ptr], None

    def evaluate(obj, pos):
        coordinates = (c.c_double * 12)(*pos)
        grad = (c.c_double * 12)()
        value = energy(c.byref(obj), coordinates)
        gradient(c.byref(obj), coordinates, grad)
        out = [value, *grad]
        if not all(math.isfinite(v) for v in out):
            raise ValueError('non-finite RDKit result')
        return value, list(grad)

    random_source = random.Random(20261205)
    geometries = [[1., 0., 0., 0., 0., 0., 0., 1., 0., .2, .3, 1.]]
    for height in (0., 1e-10, -1e-10, 1e-7, -1e-7, 1e-4, -1e-4):
        geometries.append([1., 0., 0., 0., 0., 0., 0., 1., 0., -.4, -.7, height])
    for offset in (1e-4, 1e-6, .00999, .01001):
        geometries.append([1., 0., 0., 0., 0., 0., 1., offset, 0., .2, .3, 1.])
    for index in range(8):
        center = [random_source.uniform(-1., 1.) for _ in range(3)]
        a = [random_source.uniform(.5, 1.5) for _ in range(3)]
        perp = [-a[1], a[0], 0.]
        perp_norm = math.sqrt(sum(v*v for v in perp))
        offset = 1e-5 if index % 2 == 0 else 1e-4
        b = [1.2*a[k] + offset*perp[k]/perp_norm for k in range(3)]
        w = [random_source.uniform(-1.5, 1.5) for _ in range(3)]
        geometries.append([*(center[k]+a[k] for k in range(3)), *center,
                           *(center[k]+b[k] for k in range(3)),
                           *(center[k]+w[k] for k in range(3))])
    while len(geometries) < 64:
        pos = [random_source.uniform(-2.0, 2.0) for _ in range(12)]
        vectors = [[pos[3*i+k]-pos[3+k] for k in range(3)] for i in (0, 2, 3)]
        norms = [math.sqrt(sum(v*v for v in vector)) for vector in vectors]
        normal = [vectors[0][1]*vectors[1][2]-vectors[0][2]*vectors[1][1],
                  vectors[0][2]*vectors[1][0]-vectors[0][0]*vectors[1][2],
                  vectors[0][0]*vectors[1][1]-vectors[0][1]*vectors[1][0]]
        if min(norms) > .2 and math.sqrt(sum(v*v for v in normal)) > .1:
            geometries.append(pos)

    rows = []
    for atomic_number, carbonyl in ((6, False), (6, True), (7, False), (8, False)):
        for scale in (1.0, 10.0):
            # ABI observed in this exact wheel: ForceField dimension at 0 and
            # vector<Point*> at 0x20, followed by the 40-byte contribution.
            owner = (c.c_uint64 * 128)()
            points = (c.c_void_p * 4)()
            owner[0] = 3
            owner[4] = c.addressof(points)
            owner[5] = owner[4] + c.sizeof(points)
            owner[6] = owner[5]
            obj = (c.c_uint64 * 16)()
            ctor(c.byref(obj), c.byref(owner))
            if obj[1] != c.addressof(owner) or obj[2] != 0:
                raise ValueError('unexpected contribution object layout')
            add(c.byref(obj), 0, 1, 2, 3, atomic_number, carbonyl, scale)
            if not obj[2] or obj[3] - obj[2] != 56:
                raise ValueError('unexpected parameter vector layout')
            for pos in geometries:
                value, grad = evaluate(obj, pos)
                rows.append({'atomic_number': atomic_number, 'carbonyl': carbonyl,
                             'scale': scale, 'coordinates': pos, 'energy': value, 'gradient': grad})
            if atomic_number == 6 and carbonyl and scale == 10.0:
                if abs(rows[-64]['energy'] - 110.13637788573222) > 1e-11:
                    raise ValueError('reference preflight failed')
                # Guard pointer layout and derivative sign with a finite difference.
                pos = geometries[0][:]
                pos[2] += 1e-6
                plus = evaluate(obj, pos)[0]
                pos[2] -= 2e-6
                minus = evaluate(obj, pos)[0]
                if abs((plus-minus)/2e-6 - rows[-64]['gradient'][2]) > 1e-5:
                    raise ValueError('finite difference preflight failed')
    result = {'rdkit_version': rdBase.rdkitVersion, 'platform': platform.platform(),
              'library_sha256': digest(library), 'generator_sha256': digest(__file__),
              'random_seed': 20261205, 'rows': rows}
    args.output.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n')
    print(len(rows), 'reference evaluations')


if __name__ == '__main__':
    main()
