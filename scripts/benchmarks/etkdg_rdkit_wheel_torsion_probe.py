"""Private ABI experiment: pinned Linux x86-64 RDKit wheel only."""

import ctypes as c
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdBase

RDLogger.DisableLog("rdApp.*")
if (
    platform.system() != "Linux"
    or platform.machine() != "x86_64"
    or rdBase.rdkitVersion != "2026.09.3"
):
    raise SystemExit("Requires Linux x86-64 and RDKit 2026.09.3")
lib_path = (
    Path(rdkit.__file__).resolve().parent.parent
    / "rdkit.libs/libRDKitForceFieldHelpers-a6460a5a.so.1"
)
if (
    hashlib.sha256(lib_path.read_bytes()).hexdigest()
    != "4358f011cef4f6fa74269620dca37687191215e4fae5ebdf891a6b2aa256745a"
):
    raise SystemExit("RDKit library hash mismatch")
lib = c.CDLL(str(lib_path))
ctor = getattr(
    lib, "_ZN11ForceFields9CrystalFF20TorsionAngleContribsC1EPNS_10ForceFieldE"
)
ctor.argtypes = [c.c_void_p, c.c_void_p]
ctor.restype = None
energy = getattr(lib, "_ZNK11ForceFields9CrystalFF20TorsionAngleContribs9getEnergyEPd")
energy.argtypes = [c.c_void_p, c.POINTER(c.c_double)]
energy.restype = c.c_double
grad = getattr(lib, "_ZNK11ForceFields9CrystalFF20TorsionAngleContribs7getGradEPdS2_")
grad.argtypes = [c.c_void_p, c.POINTER(c.c_double), c.POINTER(c.c_double)]
grad.restype = None


class Vec(c.Structure):
    _fields_ = [("begin", c.c_void_p), ("end", c.c_void_p), ("cap", c.c_void_p)]


class Param(c.Structure):
    _fields_ = [
        ("i", c.c_uint),
        ("j", c.c_uint),
        ("k", c.c_uint),
        ("l", c.c_uint),
        ("v", Vec),
        ("s", Vec),
    ]


class Obj(c.Structure):
    _fields_ = [
        ("vptr", c.c_void_p),
        ("owner", c.c_void_p),
        ("begin", c.c_void_p),
        ("end", c.c_void_p),
        ("cap", c.c_void_p),
    ]


assert c.sizeof(Param) == 64 and c.sizeof(Obj) == 40


def calculate(coords, terms):
    # This emulates private C++ objects and intentionally skips their destructors:
    # the backing vectors belong to Python. Run only in a disposable container.
    if len(coords) % 3 or any(
        len(t["atomIndices"]) != 4
        or len(t["V"]) != 6
        or len(t["signs"]) != 6
        or any(i < 0 or i >= len(coords) // 3 for i in t["atomIndices"])
        for t in terms
    ):
        raise ValueError("invalid torsion input")
    owner = (c.c_uint64 * 128)()
    c.cast(owner, c.POINTER(c.c_uint))[0] = 3
    obj = Obj()
    ctor(c.byref(obj), c.byref(owner))
    assert obj.owner == c.addressof(owner) and not obj.begin
    hold = []
    params = []
    for t in terms:
        vals = (c.c_double * 6)(*t["V"])
        signs = (c.c_int * 6)(*t["signs"])
        hold.extend([vals, signs])
        v = c.addressof(vals)
        s = c.addressof(signs)
        params.append(
            Param(
                *t["atomIndices"],
                Vec(v, v + c.sizeof(vals), v + c.sizeof(vals)),
                Vec(s, s + c.sizeof(signs), s + c.sizeof(signs))
            )
        )
    arr = (Param * len(params))(*params)
    obj.begin = c.addressof(arr)
    obj.end = obj.begin + c.sizeof(arr)
    obj.cap = obj.end
    point = (c.c_double * len(coords))(*coords)
    g = (c.c_double * len(coords))()
    e = energy(c.byref(obj), point)
    grad(c.byref(obj), point, g)
    return e, list(g)


# Known orthogonal torsion: E=1.0, with independent finite differences.
t = {"atomIndices": [0, 1, 2, 3], "V": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "signs": [1] * 6}
p = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0]
e, g = calculate(p, [t])
assert abs(e - 1.0) < 1e-14
for i in range(len(p)):
    h = 1e-6
    a = p.copy()
    b = p.copy()
    a[i] += h
    b[i] -= h
    fd = (calculate(a, [t])[0] - calculate(b, [t])[0]) / (2 * h)
    assert abs(fd - g[i]) < 1e-7, (i, fd, g[i])
rows = json.load(open(sys.argv[1]))["census"]
out = []
for index in (5, 78, 150, 497):
    row = next(r for r in rows if r["index"] == index)
    for seed in (1, 2, 7, 42, 100):
        m = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.useExpTorsionAnglePrefs = False
        params.useBasicKnowledge = False
        if AllChem.EmbedMolecule(m, params) != 0:
            raise ValueError("plain DG failed")
        coords = m.GetConformer().GetPositions().flatten().tolist()
        terms = [
            {k: t[k] for k in ("atomIndices", "V", "signs")} for t in row["torsions"]
        ]
        e, g = calculate(coords, terms)
        per = []
        for t in terms:
            te, tg = calculate(coords, [t])
            per.append({"energy": te, "gradient": tg})
        if not all(math.isfinite(v) for v in [e] + g):
            raise ValueError("nonfinite")
        out.append(
            {
                "index": index,
                "seed": seed,
                "smiles": row["smiles"],
                "coords": coords,
                "terms": terms,
                "energy": e,
                "gradient": g,
                "per_term": per,
            }
        )
json.dump(
    {
        "rdkit": rdBase.rdkitVersion,
        "library_sha256": hashlib.sha256(lib_path.read_bytes()).hexdigest(),
        "cases": out,
    },
    open(sys.argv[2], "w"),
    allow_nan=False,
)
print("preflight passed; cases", len(out), "terms", sum(len(x["terms"]) for x in out))
