"""ASE-style ``read``/``iread``/``write`` for atomic structures, without ASE.

Frames hold numpy arrays. ASE is only needed for :meth:`Frame.to_ase` and
:meth:`Frame.from_ase`.

    from chematic import ase_io

    last = ase_io.read("md.extxyz")                # one Frame (the last one)
    frames = ase_io.read("md.traj", index=":")     # list of Frame
    ase_io.write("out.traj", frames)
    atoms = last.to_ase()                          # requires ASE

Formats: ``"extxyz"`` (also plain ``.xyz``), ``"traj"`` (ASE binary
trajectory) and ``"vasp"`` (POSCAR/CONTCAR).

``info`` holds frame-level values, ``arrays`` per-atom values other than
numbers and positions, and ``results`` calculator results (``energy``,
``forces``, ``stress``, ...). ``constraints`` keeps the ``.traj`` constraint
records as plain dicts. POSCAR selective dynamics and velocities are not read.
"""

from __future__ import annotations

import json
import os
import struct
from itertools import islice

import numpy as np

from .chematic import PeriodicStructure, _iter_extxyz_arrays, search_elements

__all__ = ["Frame", "iread", "read", "write"]

_ARRAY_RESULTS = ("forces", "energies", "free_energies")
_INFO_RESULTS = ("energy", "free_energy", "stress", "virial", "dipole", "magmom")


class Frame:
    """One structure: ``numbers``, ``positions`` (n, 3) in Å, ``cell`` (3, 3),
    ``pbc`` (3,), ``arrays``, ``info``, ``results`` and ``constraints``."""

    def __init__(self, numbers, positions, cell=None, pbc=None, arrays=None,
                 info=None, results=None, constraints=None):
        self.numbers = np.asarray(numbers, dtype=np.int64)
        self.positions = np.asarray(positions, dtype=float).reshape(len(self.numbers), 3)
        has_cell = cell is not None
        self.cell = np.array(cell, dtype=float).reshape(3, 3) if has_cell else np.zeros((3, 3))
        if pbc is None:
            pbc = has_cell
        self.pbc = np.broadcast_to(np.asarray(pbc, dtype=bool), (3,)).copy()
        self.arrays = dict(arrays or {})
        self.info = dict(info or {})
        self.results = dict(results or {})
        self.constraints = list(constraints or [])

    def __len__(self):
        return len(self.numbers)

    def __repr__(self):
        return f"Frame(natoms={len(self)}, pbc={self.pbc.tolist()})"

    @property
    def symbols(self):
        return [_symbol(z) for z in self.numbers.tolist()]

    def to_ase(self):
        """Return an ``ase.Atoms`` with the same data."""
        from ase import Atoms
        from ase.calculators.singlepoint import SinglePointCalculator

        atoms = Atoms(numbers=self.numbers, positions=self.positions,
                      cell=self.cell, pbc=self.pbc, info=dict(self.info))
        for name, value in self.arrays.items():
            atoms.set_array(name, np.array(value))
        if self.constraints:
            from ase.constraints import dict2constraint

            atoms.set_constraint([dict2constraint(c) for c in self.constraints])
        if self.results:
            atoms.calc = SinglePointCalculator(atoms, **self.results)
        return atoms

    @classmethod
    def from_ase(cls, atoms):
        """Build a ``Frame`` from an ``ase.Atoms``."""
        arrays = {k: np.array(v) for k, v in atoms.arrays.items()
                  if k not in ("numbers", "positions")}
        results = dict(atoms.calc.results) if atoms.calc is not None else {}
        return cls(atoms.numbers, atoms.positions, atoms.cell.array, atoms.pbc,
                   arrays, atoms.info, results,
                   [c.todict() for c in atoms.constraints])


_SYMBOLS = {e.atomic_number: e.symbol for e in search_elements()}
_NUMBERS = {symbol: number for number, symbol in _SYMBOLS.items()}


def _symbol(number):
    return _SYMBOLS.get(number, "X")


# -- extxyz -----------------------------------------------------------------

_BOOL = {"T": True, "True": True, "F": False, "False": False}


def _info_value(text):
    """Type an extxyz ``key=value`` the way ASE does: int, float, bool,
    an array of one of those, or the string itself."""
    words = text.split()
    if not words:
        return text
    for kind in (int, float):
        try:
            values = [kind(w) for w in words]
        except ValueError:
            continue
        return values[0] if len(values) == 1 else np.array(values)
    if all(w in _BOOL for w in words):
        values = [_BOOL[w] for w in words]
        return values[0] if len(values) == 1 else np.array(values)
    return text


def _from_extxyz(raw):
    info = {k: _info_value(v) for k, v in raw["info"].items()}
    pbc = info.pop("pbc", None)
    arrays = {k: np.asarray(v) for k, v in raw["arrays"].items()}
    results = {k: arrays.pop(k) for k in _ARRAY_RESULTS if k in arrays}
    results.update({k: info.pop(k) for k in _INFO_RESULTS if k in info})
    stress = results.get("stress")
    if stress is not None and np.size(stress) == 9:
        s = np.reshape(stress, (3, 3))
        results["stress"] = s[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]
    return Frame(raw["numbers"], raw["positions"], raw["cell"], pbc,
                 arrays, info, results)


def _kind(array):
    return {"f": "R", "i": "I", "u": "I", "b": "L", "U": "S"}.get(array.dtype.kind)


def _words(array):
    """Rows of one per-atom column as lists of extxyz words."""
    kind = _kind(array)
    rows = array.reshape(len(array), -1).tolist()
    if kind == "R":
        return [[repr(v) for v in row] for row in rows]
    if kind == "L":
        return [["T" if v else "F" for v in row] for row in rows]
    words = [[str(v) for v in row] for row in rows]
    if kind == "S" and any(len(w.split()) != 1 for row in words for w in row):
        raise ValueError("extxyz string columns cannot hold empty or spaced values")
    return words


def _quote(key, value):
    if isinstance(value, str):
        text = value
    else:
        array = np.asarray(value)
        if _kind(array) is None:
            raise ValueError(f"info[{key!r}] of type {type(value).__name__} cannot be written to extxyz")
        text = " ".join(w for row in _words(np.atleast_1d(array).reshape(1, -1)) for w in row)
    if "\n" in text or "\r" in text:
        raise ValueError(f"info[{key!r}] contains a line break")
    if not text or any(c.isspace() or c in '="\\' for c in text):
        text = '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'
    return f"{key}={text}"


def _to_extxyz(frame):
    if frame.constraints:
        raise ValueError("extxyz cannot hold constraints; write 'traj' instead")
    columns = {"pos": frame.positions}
    info = dict(frame.info)
    for name, value in frame.arrays.items():
        columns[name] = np.asarray(value)
    for name, value in frame.results.items():
        if name in _ARRAY_RESULTS or name in ("magmoms", "charges"):
            columns[name] = np.asarray(value)
        elif name in ("stress", "virial") and np.size(value) == 6:
            xx, yy, zz, yz, xz, xy = np.ravel(value).tolist()
            info[name] = np.array([xx, xy, xz, xy, yy, yz, xz, yz, zz])
        else:
            info[name] = value
    spec = ["species:S:1"]
    rows = [[s] for s in frame.symbols]
    for name in (*columns, *info):
        if not name or any(c.isspace() or c in ':="\\' for c in name):
            raise ValueError(f"name {name!r} cannot be written to extxyz")
    if {"Lattice", "Properties", "pbc"} & set(info):
        raise ValueError("info cannot use the keys 'Lattice', 'Properties' or 'pbc'")
    for name, array in columns.items():
        kind = _kind(array)
        if kind is None or len(array) != len(frame) or array.ndim > 2:
            raise ValueError(f"array {name!r} cannot be written to extxyz")
        spec.append(f"{name}:{kind}:{1 if array.ndim == 1 else array.shape[1]}")
        for row, words in zip(rows, _words(array)):
            row.extend(words)
    head = []
    if frame.cell.any():
        head.append('Lattice="' + " ".join(map(repr, frame.cell.ravel().tolist())) + '"')
    head.append("Properties=" + ":".join(spec))
    head.extend(_quote(k, v) for k, v in info.items())
    head.append('pbc="' + " ".join("T" if p else "F" for p in frame.pbc.tolist()) + '"')
    return "".join([f"{len(frame)}\n", " ".join(head), "\n",
                    *(" ".join(row) + "\n" for row in rows)])


# -- ASE .traj (ULM container: JSON records plus raw arrays) ------------------

_MAGIC = b"- of Ulm"
_TAG = b"ASE-Trajectory  "
_DTYPES = {"bool", "int8", "int16", "int32", "int64", "uint8", "uint16",
           "uint32", "uint64", "float32", "float64", "complex64", "complex128"}
_TRAJ_ARRAYS = {"tags": "tags", "momenta": "momenta", "masses": "masses",
                "magmoms": "initial_magmoms", "charges": "initial_charges"}
_FANOUT = 42  # ASE sizes the offset table in powers of this


class _Traj:
    def __init__(self, stream):
        self.stream = stream
        self.size = stream.seek(0, os.SEEK_END)
        head = self._bytes(0, 48)
        if head[:8] != _MAGIC or head[8:24].rstrip() != _TAG.rstrip():
            raise ValueError("not an ASE trajectory file")
        _, count, table = struct.unpack("<3q", head[24:48])
        self.offsets = struct.unpack(f"<{count}q", self._bytes(table, 8 * count)) if count else ()

    def _bytes(self, offset, length):
        if offset < 0 or length < 0 or offset + length > self.size:
            raise ValueError("truncated or corrupt ASE trajectory")
        self.stream.seek(offset)
        return self.stream.read(length)

    def record(self, index):
        offset = self.offsets[index]
        length = struct.unpack("<q", self._bytes(offset, 8))[0]
        data = json.loads(self._bytes(offset + 8, length))
        return self._decode(data, data.get("_little_endian", True))

    def _array(self, shape, dtype, offset, little):
        if dtype not in _DTYPES or any(n < 0 for n in shape):
            raise ValueError(f"unsupported array in ASE trajectory: {dtype} {shape}")
        kind = np.dtype(dtype).newbyteorder("<" if little else ">")
        count = 1
        for n in shape:
            count *= n
        raw = self._bytes(offset, count * kind.itemsize)
        return np.frombuffer(raw, dtype=kind).astype(dtype).reshape(shape)

    def _decode(self, value, little):
        if isinstance(value, list):
            return [self._decode(v, little) for v in value]
        if not isinstance(value, dict):
            return value
        if "__ndarray__" in value:
            shape, dtype, data = value["__ndarray__"]
            if dtype not in _DTYPES:
                raise ValueError(f"unsupported array in ASE trajectory: {dtype}")
            return np.array(data, dtype=dtype).reshape(shape)
        out = {}
        for key, item in value.items():
            if key.endswith("."):
                if "ndarray" in item:
                    out[key[:-1]] = self._array(*item["ndarray"], little)
                else:
                    out[key[:-1]] = self._decode(item, little)
            else:
                out[key] = self._decode(item, little)
        return out

    def frame(self, index, header):
        record = self.record(index)
        if "numbers" not in record:
            record = {**header, **record}
        constraints = record.get("constraints", "[]")
        if isinstance(constraints, str):
            constraints = json.loads(constraints)
        arrays = {new: record[old] for old, new in _TRAJ_ARRAYS.items() if old in record}
        results = {k: v for k, v in record.get("calculator", {}).items()
                   if k not in ("name", "parameters")}
        return Frame(record["numbers"], record["positions"], record.get("cell"),
                     record.get("pbc"), arrays, record.get("info"), results, constraints)


def _iter_traj(path, index):
    with open(path, "rb") as stream:
        traj = _Traj(stream)
        positions = range(len(traj.offsets))[index]
        if not positions:
            return
        first = traj.record(0)
        header = {k: first[k] for k in ("numbers", "pbc", "masses", "constraints") if k in first}
        for i in positions:
            yield traj.frame(i, header)


def _jsonable(value):
    if isinstance(value, np.ndarray):
        return {"__ndarray__": [list(value.shape), value.dtype.name, value.ravel().tolist()]}
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"{type(value).__name__} cannot be written to an ASE trajectory")


class _TrajWriter:
    def __init__(self, stream):
        self.stream = stream
        self.offsets = []
        stream.write(_MAGIC + _TAG + struct.pack("<3q", 3, 0, 48))

    def _pad(self):
        self.stream.write(b"\0" * (-self.stream.tell() % 8))

    def _put(self, array):
        self._pad()
        offset = self.stream.tell()
        array = np.ascontiguousarray(array)
        if array.dtype.name not in _DTYPES:
            raise ValueError(f"array of dtype {array.dtype} cannot be written to an ASE trajectory")
        self.stream.write(array.astype(array.dtype.newbyteorder("<")).tobytes())
        return {"ndarray": [list(array.shape), array.dtype.name, offset]}

    def add(self, frame):
        record = {"version": 1, "ase_version": "3.23.0"} if not self.offsets else {}
        record["pbc"] = frame.pbc.tolist()
        record["numbers."] = self._put(frame.numbers)
        record["positions."] = self._put(frame.positions)
        record["cell"] = frame.cell.tolist()
        names = {new: old for old, new in _TRAJ_ARRAYS.items()}
        for name, value in frame.arrays.items():
            if name not in names:
                raise ValueError(f"an ASE trajectory cannot hold the array {name!r}")
            record[names[name] + "."] = self._put(value)
        if frame.constraints:
            record["constraints"] = json.dumps(frame.constraints, default=_jsonable)
        if frame.results:
            calculator = {"name": "unknown"}
            for name, value in frame.results.items():
                if np.ndim(value):
                    calculator[name + "."] = self._put(value)
                else:
                    calculator[name] = value
            record["calculator."] = calculator
        if frame.info:
            record["info"] = frame.info
        text = json.dumps(record, default=_jsonable).encode()
        self._pad()
        self.offsets.append(self.stream.tell())
        self.stream.write(struct.pack("<q", len(text)) + text)

    def close(self):
        capacity = 1
        while capacity < len(self.offsets):
            capacity *= _FANOUT
        self._pad()
        table = self.stream.tell()
        padded = self.offsets + [0] * (capacity - len(self.offsets))
        self.stream.write(struct.pack(f"<{capacity}q", *padded))
        self.stream.seek(32)
        self.stream.write(struct.pack("<2q", len(self.offsets), table))


# -- POSCAR -------------------------------------------------------------------

def _read_poscar(path):
    with open(path, encoding="utf-8") as stream:
        structure = PeriodicStructure.from_poscar(stream.read())
    numbers = []
    for site in structure.sites:
        (symbol, _), = site.species
        numbers.append(_NUMBERS[symbol])
    return Frame(numbers, structure.cartesian_positions(), structure.lattice.matrix, True)


def _to_poscar(frame):
    if not frame.cell.any():
        raise ValueError("POSCAR needs a cell")
    if frame.constraints:
        raise ValueError("POSCAR output does not keep constraints; write 'traj' instead")
    symbols = frame.symbols
    # Atom order is kept: one species block per run of equal symbols.
    runs = []
    for symbol in symbols:
        if runs and runs[-1][0] == symbol:
            runs[-1][1] += 1
        else:
            runs.append([symbol, 1])
    lines = [" ".join(s for s, _ in runs), "1.0"]
    lines += [" ".join(map(repr, row)) for row in frame.cell.tolist()]
    lines += [" ".join(s for s, _ in runs), " ".join(str(n) for _, n in runs), "Cartesian"]
    lines += [" ".join(map(repr, row)) for row in frame.positions.tolist()]
    return "\n".join(lines) + "\n"


# -- public -------------------------------------------------------------------

def _format(filename, format):
    name = os.path.basename(os.fspath(filename))
    if format is None:
        suffix = os.path.splitext(name)[1].lower()
        if suffix in (".xyz", ".extxyz"):
            format = "extxyz"
        elif suffix == ".traj":
            format = "traj"
        elif suffix in (".vasp", ".poscar") or name.startswith(("POSCAR", "CONTCAR")):
            format = "vasp"
    if format == "xyz":
        format = "extxyz"
    if format not in ("extxyz", "traj", "vasp"):
        raise ValueError("format must be 'extxyz', 'traj' or 'vasp'")
    return format


def _index(index):
    if isinstance(index, str):
        parts = [int(p) if p else None for p in index.split(":")]
        if len(parts) == 1:
            return parts[0]
        if len(parts) > 3:
            raise ValueError(f"invalid index {index!r}")
        return slice(*parts)
    return index


def iread(filename, index=":", format=None):
    """Yield the frames selected by ``index`` (an int, a slice, or ``"a:b:c"``)."""
    format = _format(filename, format)
    index = _index(index)
    if not isinstance(index, slice):
        yield read(filename, index, format)
        return
    if format == "traj":
        yield from _iter_traj(filename, index)
    elif format == "vasp":
        yield from [_read_poscar(filename)][index]
    elif any(v is not None and v < 0 for v in (index.start, index.stop, index.step)):
        yield from [_from_extxyz(raw) for raw in _iter_extxyz_arrays(filename)][index]
    else:
        frames = _iter_extxyz_arrays(filename)
        for raw in islice(frames, index.start, index.stop, index.step):
            yield _from_extxyz(raw)


def read(filename, index=-1, format=None):
    """Read one :class:`Frame` (default: the last), or a list for a slice."""
    format = _format(filename, format)
    index = _index(index)
    if isinstance(index, slice):
        return list(iread(filename, index, format))
    if format == "traj":
        with open(filename, "rb") as stream:
            position = range(len(_Traj(stream).offsets))[index]
        return next(_iter_traj(filename, slice(position, position + 1)))
    if format == "vasp":
        return [_read_poscar(filename)][index]
    frames = _iter_extxyz_arrays(filename)
    if index >= 0:
        for raw in islice(frames, index, None):
            return _from_extxyz(raw)
    else:
        tail = []
        for raw in frames:
            tail.append(raw)
            del tail[:index]
        if len(tail) == -index:
            return _from_extxyz(tail[0])
    raise IndexError("frame index out of range")


def write(filename, images, format=None, append=False):
    """Write a frame or a sequence of frames (``Frame`` or ``ase.Atoms``)."""
    format = _format(filename, format)
    if isinstance(images, Frame) or hasattr(images, "get_positions"):
        images = [images]
    frames = (f if isinstance(f, Frame) else Frame.from_ase(f) for f in images)
    if format == "extxyz":
        with open(filename, "a" if append else "w", encoding="utf-8", newline="\n") as stream:
            for frame in frames:
                stream.write(_to_extxyz(frame))
        return
    if append:
        raise ValueError("append is only supported for extxyz")
    if format == "vasp":
        frames = list(frames)
        if len(frames) != 1:
            raise ValueError("POSCAR holds exactly one frame")
        text = _to_poscar(frames[0])
        with open(filename, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
        return
    partial = os.fspath(filename) + ".partial"
    try:
        with open(partial, "wb") as stream:
            writer = _TrajWriter(stream)
            for frame in frames:
                writer.add(frame)
            writer.close()
        os.replace(partial, filename)
    finally:
        if os.path.exists(partial):
            os.remove(partial)
