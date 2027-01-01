"""
chematic.rdkit_compat — RDKit API compatibility layer for chematic.

Provides a drop-in subset of the RDKit Python API so that common RDKit
workflows can run with minimal changes in environments where RDKit is
unavailable (WASM, serverless, pure-Rust services, no-conda Python envs).

Usage::

    from chematic import rdkit_compat as Chem
    from chematic.rdkit_compat import Descriptors, rdMolDescriptors, DataStructs

    mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    print(Descriptors.MolWt(mol))            # 180.16
    print(rdMolDescriptors.CalcTPSA(mol))    # 63.6
    fp = rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, 2)
    print(DataStructs.TanimotoSimilarity(fp, fp))  # 1.0

Common Morgan imports from both ``rdkit.Chem.AllChem`` and
``rdkit.Chem.rdFingerprintGenerator`` are also supported. Unsupported options
raise explicitly rather than silently changing the fingerprint algorithm.

Known differences vs RDKit:

- ``GetMorganFingerprintAsBitVect`` and ``GetMorganGenerator`` return RDKit's
  Morgan bits (from 1.4.0; before, chematic's own ECFP bits) for radius 0-3 and
  ``nBits`` 128-2048 in powers of two; other values raise ``ValueError``.
- ``SanitizeMol`` / ``Kekulize`` are no-ops — chematic sanitizes on parse.
- ``SDMolSupplier.__len__`` performs an O(n) scan; avoid in hot loops.
- ``Mol``'s atom/bond objects (``GetAtomWithIdx``, ``GetBonds``) are
  read-only; use ``RWMol`` for structure editing (``AddAtom``/``AddBond``/
  ``RemoveAtom``/``RemoveBond``/``GetMol``) — a smaller subset than RDKit's
  ``RWMol`` (no mid-edit atom/bond iteration; call ``GetMol()`` first).
- ``MolFromSmarts`` returns a lightweight query object; SMARTS pattern
  matching is delegated to ``chematic.smarts_match``.
"""

from __future__ import annotations

import math
import sys
from typing import TYPE_CHECKING

from . import _compat_descriptor_names as _descriptor_names
from ._compat_atomic_weights import ATOMIC_WEIGHTS as _ATOMIC_WEIGHTS
from ._compat_counts import SparseIntVect as SparseIntVect, overlap as _overlap
from ._compat_props import Properties as _Properties

if TYPE_CHECKING:
    import numpy as np
    from ._numpy_fingerprint import _BitVectorSource

__all__ = [
    "Mol", "Atom", "Bond", "BondType", "RingInfo", "RWMol",
    "ExplicitBitVect", "LayeredFingerprint", "LayeredAtomCounts", "LayeredBitMask", "rdMIF",
    "PatternFingerprint", "PatternAtomCounts", "PatternBitMask",
    "MolFromSmiles", "MolToSmiles", "MolFromMolBlock", "MolFromMolFile",
    "MolToMolBlock", "SanitizeMol", "Kekulize", "AddHs", "RemoveHs",
    "MolFromSmarts", "DeleteSubstructs", "ReplaceSubstructs", "ReplaceSidechains",
    "RenumberAtoms", "GetAdjacencyMatrix", "GetDistanceMatrix",
    "CanonSmiles", "AllChem", "rdFingerprintGenerator",
    "MolFromMrvBlock", "MolFromMrvFile", "MolToMrvBlock", "MolToMrvFile",
    "SDMolSupplier", "SDWriter", "SmilesMolSupplier", "SmilesWriter",
    "TDTMolSupplier", "TDTWriter",
    "inchi", "MolToInchi", "MolToInchiKey", "MolFromInchi", "rdMolStandardize", "MolStandardize",
    "MurckoScaffold", "Scaffolds", "BRICS", "Recap", "rdFMCS", "RDLogger",
    "Chem", "Crippen", "Lipinski", "GraphDescriptors", "MolSurf", "Fragments", "QED",
    "Descriptors", "rdMolDescriptors", "DataStructs", "pyAvalonTools", "rdAlignment", "rdInfoTheory", "rdMetricMatrixCalc", "MetricBitVector", "Scoring", "RankedScoreRow",
]


from ._point_alignment import rdAlignment
from ._info_theory import rdInfoTheory
from ._graph_matrices import (
    AdjacencyMatrix as _AdjacencyMatrix,
    DistanceMatrix as _DistanceMatrix,
    adjacency_matrix as _adjacency_matrix,
    distance_matrix as _distance_matrix,
)
from ._metric_matrix import MetricBitVector as MetricBitVector, rdMetricMatrixCalc as rdMetricMatrixCalc
from ._scoring_enrichment import RankedScoreRow as RankedScoreRow, Scoring as Scoring

import chematic as _ch
from . import chematic as _native

from typing import Optional, Sequence, SupportsIndex, cast
from ._layered_counts import (
    LayeredAtomCounts as LayeredAtomCounts,
    LayeredBitMask as LayeredBitMask,
    LayeredResult as _LayeredResult,
    prepare as _prepare_layered,
)
from ._coulomb_field import Coulomb as _Coulomb
from ._coulomb_dielectric import CoulombDielectric as _CoulombDielectric
from ._pattern_inputs import (
    PatternAtomCounts as PatternAtomCounts,
    PatternBitMask as PatternBitMask,
    prepare as _prepare_pattern,
)


_MISSING = object()


# ---------------------------------------------------------------------------
# ExplicitBitVect — RDKit-compatible bit vector
# ---------------------------------------------------------------------------

_BYTE_ON_BITS = tuple(tuple(i for i in range(8) if byte & (1 << i)) for byte in range(256))
_BYTE_BIT_STRINGS = tuple("".join("1" if byte & (1 << i) else "0" for i in range(8)) for byte in range(256))


class ExplicitBitVect:
    """RDKit-compatible bit vector backed by a bytearray (LSB-first)."""

    __slots__ = ("_nbits", "_bits")

    def __init__(self, nBits: int) -> None:
        self._nbits = nBits
        self._bits = bytearray((nBits + 7) // 8)

    def GetNumBits(self) -> int:
        return self._nbits

    def __len__(self) -> int:
        return self._nbits

    def GetNumOnBits(self) -> int:
        return sum(byte.bit_count() for byte in self._bits)

    def GetBit(self, i: int) -> bool:
        if i < 0 or i >= self._nbits:
            raise IndexError(i)
        return bool(self._bits[i >> 3] & (1 << (i & 7)))

    def SetBit(self, i: int) -> None:
        if i < 0 or i >= self._nbits:
            raise IndexError(i)
        self._bits[i >> 3] |= 1 << (i & 7)

    def UnSetBit(self, i: int) -> None:
        if i < 0 or i >= self._nbits:
            raise IndexError(i)
        self._bits[i >> 3] &= ~(1 << (i & 7)) & 0xFF

    def SetBitsFromList(self, bits) -> None:
        for i in bits:
            self.SetBit(i)

    def _combined(self, other: "ExplicitBitVect", operator) -> "ExplicitBitVect":
        if not isinstance(other, ExplicitBitVect) or other._nbits != self._nbits:
            raise ValueError("bit vectors must have the same number of bits")
        result = ExplicitBitVect(self._nbits)
        result._bits = bytearray(map(operator, self._bits, other._bits))
        return result

    def __and__(self, other):
        return self._combined(other, int.__and__)

    def __or__(self, other):
        return self._combined(other, int.__or__)

    def __xor__(self, other):
        return self._combined(other, int.__xor__)

    def __invert__(self) -> "ExplicitBitVect":
        result = ExplicitBitVect(self._nbits)
        for i in range(self._nbits):
            if not self.GetBit(i):
                result.SetBit(i)
        return result

    def __eq__(self, other):
        if not isinstance(other, ExplicitBitVect):
            return NotImplemented
        return self._nbits == other._nbits and self._bits == other._bits

    __hash__ = None  # type: ignore[assignment]

    def GetOnBits(self) -> list:
        if type(self) is not ExplicitBitVect or len(self._bits) * 8 < self._nbits:
            return [i for i in range(self._nbits) if self.GetBit(i)]
        return [
            byte_index * 8 + bit
            for byte_index, value in enumerate(self._bits)
            for bit in _BYTE_ON_BITS[value]
            if byte_index * 8 + bit < self._nbits
        ]

    def ToBitString(self) -> str:
        if type(self) is not ExplicitBitVect or len(self._bits) * 8 < self._nbits:
            return "".join("1" if self.GetBit(i) else "0" for i in range(self._nbits))
        return "".join(_BYTE_BIT_STRINGS[value] for value in self._bits)[:max(0, self._nbits)]

    def _to_bytes(self) -> bytes:
        return bytes(self._bits)

    @classmethod
    def _from_bytes(cls, data: bytes, nBits: int) -> "ExplicitBitVect":
        bv = cls(nBits)
        n = min(len(data), len(bv._bits))
        bv._bits[:n] = data[:n]
        return bv

    def __repr__(self) -> str:
        return f"ExplicitBitVect({self._nbits})"


def LayeredFingerprint(
    mol: Mol,
    layerFlags: SupportsIndex = 0xFFFFFFFF,
    minPath: SupportsIndex = 1,
    maxPath: SupportsIndex = 7,
    fpSize: SupportsIndex = 2048,
    atomCounts: Optional[LayeredAtomCounts] = None,
    setOnlyBits: Optional[LayeredBitMask] = None,
    branchedPaths: bool = True,
    fromAtoms: Optional[Sequence[SupportsIndex]] = None,
    *,
    maxVisits: SupportsIndex = 1_000_000,
    maxPaths: SupportsIndex = 100_000,
) -> ExplicitBitVect:
    """Compute Layered bits and update checked caller-owned u32 counters.

    Args:
        mol: A compatibility Mol containing the indexed native graph.
        atomCounts: Optional plain list or writable, non-overlapping uint32
            ndarray covering the atoms. Seeds accumulate with u32 wrapping.
        setOnlyBits: Optional binary bit-vector mask with fpSize bits.
        maxVisits: Native enumeration visit budget; exhaustion returns no result.
        maxPaths: Native selected-path budget; exhaustion returns no result.

    Returns:
        An ExplicitBitVect. All calculation and conversion finishes before the
        caller's counters are updated; trailing counter entries stay unchanged.

    Raises:
        TypeError: Wrong input types, including bool in integer fields.
        ValueError: Invalid bounds, unsupported graphs or exhausted budgets.
    """
    if not isinstance(mol, Mol):
        raise TypeError("mol must be a chematic.rdkit_compat.Mol")
    options, counters = _prepare_layered(
        mol.GetNumAtoms(),
        layerFlags,
        minPath,
        maxPath,
        fpSize,
        atomCounts,
        setOnlyBits,
        branchedPaths,
        fromAtoms,
        maxVisits,
        maxPaths,
    )
    result = cast(_LayeredResult, mol._mol.rdkit_layered_config(**options))
    fingerprint = ExplicitBitVect._from_bytes(result["bits"], options["nbits"])
    counters.commit(result["atom_counts"])
    return fingerprint


def PatternFingerprint(
    mol: Mol,
    fpSize: SupportsIndex = 2048,
    atomCounts: Optional[PatternAtomCounts] = None,
    setOnlyBits: Optional[PatternBitMask] = None,
    tautomerFingerprints: bool = False,
) -> ExplicitBitVect:
    """Return the native Pattern fingerprint with checked compatibility inputs.

    Args:
        mol: A concrete compatibility Mol, at most 1024 atoms/4096 bonds.
        fpSize: Power of two from 1 through 2048. Smaller widths fold the native
            2048-bit hashes exactly. Other widths are rejected.
        atomCounts: Optional plain u32-valued list or writable non-overlapping
            1D uint32 ndarray covering all atoms (an empty destination is also
            accepted). Validated but unchanged, matching pinned RDKit behavior.
        setOnlyBits: Optional structural binary vector of fpSize bits. Validated
            but does not filter output, matching pinned RDKit behavior.
        tautomerFingerprints: Only False is supported by the native algorithm.

    Returns:
        An independent ExplicitBitVect. The existing concrete-molecule native
        Pattern algorithm and its chemistry compatibility limits are retained.

    Raises:
        TypeError: Invalid molecule, option, vector or counter type.
        ValueError: Unsupported width/mode, bad counts/mask or graph size limit.

    All options are validated before native calculation. This does not create
    atom contribution counts; use LayeredFingerprint for its documented counter
    behavior. Query molecules and MolBundle overloads are outside this profile.
    """
    if not isinstance(mol, Mol):
        raise TypeError("mol must be a concrete chematic.rdkit_compat.Mol")
    width = _prepare_pattern(
        mol.GetNumAtoms(), mol.GetNumBonds(), fpSize, atomCounts,
        setOnlyBits, tautomerFingerprints,
    )
    raw = mol._mol.rdkit_pattern_fp()
    return _fold_bits(raw, width)


def _fp_bytes(fp) -> bytes:
    return fp._to_bytes() if isinstance(fp, ExplicitBitVect) else fp


def _fold_bits(raw: bytes, nbits: int) -> "ExplicitBitVect":
    """Fold a 2048-bit fingerprint to *nbits* via modulo (RDKit-style nBits)."""
    src = ExplicitBitVect._from_bytes(raw, 2048)
    bv = ExplicitBitVect(nbits)
    for i in src.GetOnBits():
        bv.SetBit(i % nbits)
    return bv


# ---------------------------------------------------------------------------
# BondType constants
# ---------------------------------------------------------------------------

class BondType:
    """RDKit-compatible bond type constants."""
    SINGLE   = "SINGLE"
    DOUBLE   = "DOUBLE"
    TRIPLE   = "TRIPLE"
    AROMATIC = "AROMATIC"
    OTHER    = "OTHER"


class HybridizationType:
    """RDKit-compatible hybridization constants."""
    UNSPECIFIED = "UNSPECIFIED"
    S = "S"
    SP = "SP"
    SP2 = "SP2"
    SP3 = "SP3"
    SP2D = "SP2D"
    SP3D = "SP3D"
    SP3D2 = "SP3D2"


class ChiralType:
    """RDKit-compatible chiral tag constants."""
    CHI_UNSPECIFIED = "CHI_UNSPECIFIED"
    CHI_TETRAHEDRAL_CW = "CHI_TETRAHEDRAL_CW"
    CHI_TETRAHEDRAL_CCW = "CHI_TETRAHEDRAL_CCW"
    CHI_SQUAREPLANAR = "CHI_SQUAREPLANAR"
    CHI_TRIGONALBIPYRAMIDAL = "CHI_TRIGONALBIPYRAMIDAL"
    CHI_OCTAHEDRAL = "CHI_OCTAHEDRAL"


class BondStereo:
    """RDKit-compatible double-bond stereo constants."""
    STEREONONE = "STEREONONE"
    STEREOANY = "STEREOANY"
    STEREOZ = "STEREOZ"
    STEREOE = "STEREOE"


_HYBRIDIZATION = {
    0: HybridizationType.UNSPECIFIED, 1: HybridizationType.S, 2: HybridizationType.SP,
    3: HybridizationType.SP2, 4: HybridizationType.SP3, 5: HybridizationType.SP3D,
    6: HybridizationType.SP3D2, 7: HybridizationType.SP2D,
}
_CHIRAL_TAG = {
    0: ChiralType.CHI_UNSPECIFIED, 1: ChiralType.CHI_TETRAHEDRAL_CW,
    2: ChiralType.CHI_TETRAHEDRAL_CCW, 6: ChiralType.CHI_SQUAREPLANAR,
    7: ChiralType.CHI_TRIGONALBIPYRAMIDAL, 8: ChiralType.CHI_OCTAHEDRAL,
}
_BOND_STEREO = {
    0: BondStereo.STEREONONE, 1: BondStereo.STEREOANY,
    2: BondStereo.STEREOZ, 3: BondStereo.STEREOE,
}

# RDKit's allowed valences of the elements that can be aromatic.
_AROMATIC_VALENCES = {
    5: (3,), 6: (4,), 7: (3,), 8: (2,), 14: (4,), 15: (3, 5), 16: (2, 4, 6),
    33: (3, 5), 34: (2, 4, 6), 52: (2, 4, 6),
}


# ---------------------------------------------------------------------------
# Atom wrapper
# ---------------------------------------------------------------------------

class Atom(_Properties):
    """Read-only wrapper around a chematic atom (RDKit-compatible).

    ``Atom(8)`` or ``Atom("O")`` makes a new atom to give to ``RWMol.AddAtom``.
    Only ``GetAtomicNum`` works on such an atom.
    """

    __slots__ = ("_mol", "_idx")

    def _props(self) -> dict:
        return self._mol._atom_props.setdefault(self._idx, {})

    def _builtin_props(self) -> dict:
        number = self.GetAtomMapNum()
        return {"molAtomMapNumber": number} if number else {}

    def __init__(self, mol: "Mol | int | str", idx: int | None = None) -> None:
        if idx is None:
            number = _ch.element_atomic_number(mol) if isinstance(mol, str) else mol
            if not isinstance(number, int) or isinstance(number, bool):
                raise TypeError(f"invalid atom spec: {mol!r}")
            self._mol, self._idx = None, -number
        else:
            self._mol = mol
            self._idx = idx

    def _d(self):
        # (symbol, atomic_num, formal_charge, is_aromatic, non_node_h, degree, is_in_ring)
        return self._mol._get_atom_cache()[self._idx]

    def GetIdx(self) -> int:           return self._idx
    def GetSymbol(self) -> str:        return self._d()[0]
    def GetAtomicNum(self) -> int:
        return -self._idx if self._mol is None else self._d()[1]

    def GetFormalCharge(self) -> int:  return self._d()[2]
    def GetIsAromatic(self) -> bool:   return self._d()[3]

    def GetTotalNumHs(self, includeNeighbors: bool = False) -> int:
        count = self._d()[4]
        if includeNeighbors:
            count += sum(n.GetAtomicNum() == 1 for n in self.GetNeighbors())
        return count
    def GetDegree(self) -> int:        return self._d()[5]
    def GetTotalDegree(self) -> int:   return self._d()[5] + self._d()[4]
    def IsInRing(self) -> bool:        return self._d()[6]

    def _info(self):
        return self._mol._get_perception()[0][self._idx]

    def GetHybridization(self) -> str:    return _HYBRIDIZATION[self._info()[0]]
    def GetChiralTag(self) -> str:        return _CHIRAL_TAG[self._info()[1]]
    def GetNumExplicitHs(self) -> int:    return self._info()[3]
    def GetNumImplicitHs(self) -> int:    return self._info()[2] - self._info()[3]
    def GetIsotope(self) -> int:          return self._info()[4]
    def GetAtomMapNum(self) -> int:       return self._info()[5]

    def GetBonds(self) -> tuple:
        return tuple(Bond(self._mol, i) for i in self._mol._get_adjacency()[self._idx])

    def GetNeighbors(self) -> tuple:
        return tuple(b.GetOtherAtom(self) for b in self.GetBonds())

    def GetTotalValence(self) -> int:
        total_hs = self._info()[2]
        valence = float(total_hs)
        for bond in self.GetBonds():
            if bond.GetBondType() == BondType.OTHER:  # dative: counts for the acceptor
                valence += 1.0 if bond.GetEndAtomIdx() == self._idx else 0.0
            else:
                valence += bond.GetBondTypeAsDouble()
        allowed = _AROMATIC_VALENCES.get(self.GetAtomicNum() - self.GetFormalCharge())
        if self.GetIsAromatic() and allowed and valence > allowed[0]:
            lower = max(v for v in allowed if v <= valence)
            if valence - lower <= 1.5:
                valence = float(lower)
        return int(valence + 0.1)

    def IsInRingSize(self, size: int) -> bool:
        return self._mol._get_ring_info().IsAtomInRingOfSize(self._idx, size)

    def GetImplicitValence(self) -> int:
        return self.GetNumImplicitHs()

    def GetExplicitValence(self) -> int:
        return self.GetTotalValence() - self.GetNumImplicitHs()

    def GetMass(self) -> float:
        number, isotope = self.GetAtomicNum(), self.GetIsotope()
        if not isotope:
            return _ATOMIC_WEIGHTS[number]
        for nuclide in _ch.nuclide_info(number):
            if nuclide["mass_number"] == isotope:
                return nuclide["mass_da"]
        return float(isotope)

    def GetOwningMol(self) -> "Mol":
        return self._mol

    def __repr__(self) -> str:
        return f"Atom({self._idx}, {self._d()[0]})"


# ---------------------------------------------------------------------------
# Bond wrapper
# ---------------------------------------------------------------------------

_BOND_TYPE_TO_DOUBLE = {"SINGLE": 1.0, "DOUBLE": 2.0, "TRIPLE": 3.0, "AROMATIC": 1.5}


class Bond(_Properties):
    """Read-only wrapper around a chematic bond (RDKit-compatible)."""

    __slots__ = ("_mol", "_idx")

    def _props(self) -> dict:
        return self._mol._bond_props.setdefault(self._idx, {})

    def __init__(self, mol: "Mol", idx: int) -> None:
        self._mol = mol
        self._idx = idx

    def _d(self):
        # (atom1_idx, atom2_idx, bond_type_str, is_aromatic)
        return self._mol._get_bond_cache()[self._idx]

    def GetIdx(self) -> int:           return self._idx
    def GetBeginAtomIdx(self) -> int:  return self._d()[0]
    def GetEndAtomIdx(self) -> int:    return self._d()[1]
    def GetBeginAtom(self) -> Atom:    return Atom(self._mol, self._d()[0])
    def GetEndAtom(self) -> Atom:      return Atom(self._mol, self._d()[1])
    def GetBondType(self) -> str:      return self._d()[2]
    def GetIsAromatic(self) -> bool:   return self._d()[3]

    def GetBondTypeAsDouble(self) -> float:
        return _BOND_TYPE_TO_DOUBLE.get(self._d()[2], 0.0)

    def GetOtherAtomIdx(self, thisIdx: int) -> int:
        a1, a2 = self._d()[0], self._d()[1]
        if thisIdx == a1: return a2
        if thisIdx == a2: return a1
        raise ValueError(f"Atom {thisIdx} is not an endpoint of bond {self._idx}")

    def IsInRing(self) -> bool:
        return self._mol._get_ring_info().NumBondRings(self._idx) > 0

    def GetOtherAtom(self, what: Atom) -> Atom:
        return Atom(self._mol, self.GetOtherAtomIdx(what.GetIdx()))

    def IsInRingSize(self, size: int) -> bool:
        return self._mol._get_ring_info().IsBondInRingOfSize(self._idx, size)

    def GetValenceContrib(self, atom: Atom) -> float:
        idx = atom.GetIdx()
        if idx not in self._d()[:2]:
            return 0.0
        if self.GetBondType() == BondType.OTHER:  # dative: counts for the acceptor
            return 1.0 if self.GetEndAtomIdx() == idx else 0.0
        return self.GetBondTypeAsDouble()

    def GetOwningMol(self) -> "Mol":
        return self._mol

    def _info(self):
        # (conjugated, stereo, stereo atoms), by the bond's two atoms
        a1, a2 = self._d()[0], self._d()[1]
        return self._mol._get_perception()[1][frozenset((a1, a2))]

    def GetIsConjugated(self) -> bool:  return self._info()[0]
    def GetStereo(self) -> str:         return _BOND_STEREO[self._info()[1]]
    def GetStereoAtoms(self) -> list:   return list(self._info()[2])

    def __repr__(self) -> str:
        d = self._d()
        return f"Bond({d[0]}-{d[1]}, {d[2]})"


# ---------------------------------------------------------------------------
# RingInfo wrapper
# ---------------------------------------------------------------------------

class RingInfo:
    """RDKit-compatible ring information wrapper.

    Rings are the symmetrized SSSR, as after RDKit's sanitization. The order of
    the rings and of the atoms inside one can differ from RDKit's.
    """

    __slots__ = ("_atom_rings", "_bond_rings", "_atom_rc", "_bond_rc")

    def __init__(self, mol: "Mol") -> None:
        atom_rings_raw = mol._mol._rdkit_ring_atoms()
        self._atom_rings = tuple(tuple(r) for r in atom_rings_raw)

        bond_cache = mol._get_bond_cache()
        bond_lookup = {
            (min(b[0], b[1]), max(b[0], b[1])): i
            for i, b in enumerate(bond_cache)
        }

        bond_rings = []
        for ring in atom_rings_raw:
            n = len(ring)
            br = []
            for i in range(n):
                key = (min(ring[i], ring[(i + 1) % n]), max(ring[i], ring[(i + 1) % n]))
                if key in bond_lookup:
                    br.append(bond_lookup[key])
            bond_rings.append(tuple(br))
        self._bond_rings = tuple(bond_rings)

        n_atoms = len(mol._get_atom_cache())
        ac = [0] * n_atoms
        for ring in self._atom_rings:
            for a in ring:
                ac[a] += 1
        self._atom_rc = tuple(ac)

        n_bonds = len(bond_cache)
        bc = [0] * n_bonds
        for ring in self._bond_rings:
            for b in ring:
                bc[b] += 1
        self._bond_rc = tuple(bc)

    def NumRings(self) -> int:
        return len(self._atom_rings)

    def AtomRings(self):
        return self._atom_rings

    def BondRings(self):
        return self._bond_rings

    def NumAtomRings(self, idx: int) -> int:
        if idx < 0 or idx >= len(self._atom_rc):
            raise IndexError(idx)
        return self._atom_rc[idx]

    def NumBondRings(self, idx: int) -> int:
        if idx < 0 or idx >= len(self._bond_rc):
            raise IndexError(idx)
        return self._bond_rc[idx]

    def AtomRingSizes(self, idx: int) -> tuple:
        return tuple(len(r) for r in self._atom_rings if idx in r)

    def BondRingSizes(self, idx: int) -> tuple:
        return tuple(len(r) for r in self._bond_rings if idx in r)

    def IsAtomInRingOfSize(self, idx: int, size: int) -> bool:
        return size in self.AtomRingSizes(idx)

    def IsBondInRingOfSize(self, idx: int, size: int) -> bool:
        return size in self.BondRingSizes(idx)

    def MinAtomRingSize(self, idx: int) -> int:
        return min(self.AtomRingSizes(idx), default=0)

    def MinBondRingSize(self, idx: int) -> int:
        return min(self.BondRingSizes(idx), default=0)

    def AreAtomsInSameRing(self, idx1: int, idx2: int) -> bool:
        return any(idx1 in r and idx2 in r for r in self._atom_rings)

    def AreBondsInSameRing(self, idx1: int, idx2: int) -> bool:
        return any(idx1 in r and idx2 in r for r in self._bond_rings)

    def AreAtomsInSameRingOfSize(self, idx1: int, idx2: int, size: int) -> bool:
        return any(len(r) == size and idx1 in r and idx2 in r for r in self._atom_rings)

    def AreBondsInSameRingOfSize(self, idx1: int, idx2: int, size: int) -> bool:
        return any(len(r) == size and idx1 in r and idx2 in r for r in self._bond_rings)


def _rdkit_bond_table(mol) -> list:
    """The bonds of a molecule read from SMILES, indexed and directed as RDKit does."""
    table = mol.bond_table
    try:
        parsed = mol.rdkit_parsed()
    except ValueError:  # RDKit's reading rejects it: keep chematic's order
        return table
    reordered = parsed.bond_table
    return reordered if len(reordered) == len(table) else table


def _rdkit_atom_table(mol) -> list:
    """``atom_table`` with the charges RDKit's sanitization leaves (as in perchlorate)."""
    table = mol.atom_table
    try:
        parsed = mol.rdkit_parsed().atom_table
    except ValueError:
        return table
    if len(parsed) != len(table) or any(a[1] != b[1] for a, b in zip(table, parsed)):
        return table
    return [a[:2] + (b[2],) + a[3:] for a, b in zip(table, parsed)]


# ---------------------------------------------------------------------------
# Mol wrapper
# ---------------------------------------------------------------------------

class Mol:
    """Thin wrapper around ``chematic.Mol`` with RDKit-compatible methods."""

    __slots__ = ("_mol", "_atom_cache", "_bond_cache", "_ring_info_cache", "_descriptor_cache",
                 "_from_smiles", "_perception_cache", "_adjacency_cache", "_conformers",
                 "_atom_props", "_bond_props")

    def __init__(self, mol: _ch.Mol) -> None:
        self._mol = mol
        self._atom_cache = None
        self._bond_cache = None
        self._ring_info_cache = None
        self._descriptor_cache = None
        self._perception_cache = None
        self._adjacency_cache = None
        self._from_smiles = False
        self._conformers: list = []
        self._atom_props: dict = {}
        self._bond_props: dict = {}

    def _replace(self, native) -> None:
        """Change this molecule in place, dropping everything derived from it."""
        self._mol = native
        self._atom_cache = self._bond_cache = self._ring_info_cache = None
        self._descriptor_cache = self._perception_cache = self._adjacency_cache = None

    def _descriptors(self) -> dict:
        """RDKit's 217 descriptors, computed once per molecule."""
        if self._descriptor_cache is None:
            self._descriptor_cache = self._mol.rdkit_descriptors()
        return self._descriptor_cache

    # -- lazy caches for atom/bond tables ------------------------------------

    def _get_atom_cache(self):
        if self._atom_cache is None:
            mol = self._mol
            self._atom_cache = _rdkit_atom_table(mol) if self._from_smiles else mol.atom_table
        return self._atom_cache

    def _get_bond_cache(self):
        if self._bond_cache is None:
            mol = self._mol
            self._bond_cache = _rdkit_bond_table(mol) if self._from_smiles else mol.bond_table
        return self._bond_cache

    def _get_perception(self):
        """``(atoms, bonds)`` as RDKit perceives them, bonds keyed by atom pair."""
        if self._perception_cache is None:
            info = self._mol._rdkit_atom_bond_info()
            if info is None:
                raise NotImplementedError(
                    "atom and bond perception is not available for a molecule with "
                    "hydrogen graph atoms or one that RDKit's reading rejects"
                )
            atoms, bonds = info
            table = self._mol.bond_table
            self._perception_cache = (atoms, {
                frozenset(table[i][:2]): (conjugated, stereo, stereo_atoms)
                for i, conjugated, stereo, stereo_atoms in bonds
            })
        return self._perception_cache

    def _get_adjacency(self):
        if self._adjacency_cache is None:
            adjacency = [[] for _ in range(self.GetNumAtoms())]
            for i, bond in enumerate(self._get_bond_cache()):
                adjacency[bond[0]].append(i)
                adjacency[bond[1]].append(i)
            self._adjacency_cache = adjacency
        return self._adjacency_cache

    def GetBondBetweenAtoms(self, idx1: int, idx2: int):
        for b in self._get_adjacency()[idx1]:
            bond = self._get_bond_cache()[b]
            if idx2 in (bond[0], bond[1]):
                return Bond(self, b)
        return None

    def _get_ring_info(self) -> "RingInfo":
        if self._ring_info_cache is None:
            self._ring_info_cache = RingInfo(self)
        return self._ring_info_cache

    def GetRingInfo(self) -> "RingInfo":
        return self._get_ring_info()

    # -- atom / bond counts --------------------------------------------------

    def GetNumAtoms(self, onlyHeavy: bool = False, onlyExplicit: bool = True) -> int:
        if onlyHeavy:
            return self._mol.heavy_atoms
        if onlyExplicit:
            return self._mol.atom_count
        return self._mol.atom_count + sum(a[4] for a in self._get_atom_cache())

    def GetNumHeavyAtoms(self) -> int:
        return self._mol.heavy_atoms

    def GetNumBonds(self, onlyHeavy: bool = True) -> int:
        count = len(self._get_bond_cache())
        if not onlyHeavy:  # also count the bonds to implicit hydrogens
            count += sum(a[4] for a in self._get_atom_cache())
        return count

    # -- atom / bond iteration -----------------------------------------------

    def GetAtoms(self):
        """Iterate over all heavy atoms as ``Atom`` objects."""
        return (Atom(self, i) for i in range(self.GetNumAtoms()))

    def GetBonds(self):
        """Iterate over all bonds as ``Bond`` objects."""
        return (Bond(self, i) for i in range(self.GetNumBonds()))

    def GetAtomWithIdx(self, idx: int) -> "Atom":
        if idx < 0 or idx >= self.GetNumAtoms():
            raise IndexError(idx)
        return Atom(self, idx)

    def GetBondWithIdx(self, idx: int) -> "Bond":
        if idx < 0 or idx >= self.GetNumBonds():
            raise IndexError(idx)
        return Bond(self, idx)

    def GetAromaticAtoms(self) -> tuple:
        return tuple(a for a in self.GetAtoms() if a.GetIsAromatic())

    # -- SMILES / InChI ------------------------------------------------------

    def GetSmiles(self) -> str:
        return MolToSmiles(self)

    # -- Substructure --------------------------------------------------------

    def HasSubstructMatch(self, query, useChirality: bool = False) -> bool:
        """SMARTS query/string, or another Mol matched with RDKit mol-query
        semantics (atomic number, nonzero charge/isotope, bond type). With
        ``useChirality=True`` tetrahedral and E/Z stereo must also agree."""
        if isinstance(query, Mol):
            return _ch.has_mol_substruct(self._mol, query._mol, useChirality)
        pattern = query._pattern if isinstance(query, _SmartsQuery) else query
        if isinstance(pattern, str):
            return _ch.smarts_match(pattern, self._mol, useChirality)
        return False

    def _smarts_find(self, query, uniquify: bool = True, maxMatches: int = 1000,
                     useChirality: bool = False) -> list:
        if isinstance(query, Mol):
            return _ch.mol_substruct_matches(
                self._mol, query._mol, uniquify, maxMatches, useChirality)
        pattern = query._pattern if isinstance(query, _SmartsQuery) else query
        if isinstance(pattern, str):
            return _ch.smarts_find(pattern, self._mol, useChirality, uniquify)
        return []

    def GetSubstructMatch(self, query, useChirality: bool = False) -> tuple:
        """First substructure match as a tuple of atom indices (``()`` if none)."""
        matches = self._smarts_find(query, True, 1, useChirality)
        return tuple(matches[0]) if matches else ()

    def GetSubstructMatches(self, query, uniquify: bool = True, useChirality: bool = False,
                            maxMatches: int = 1000) -> tuple:
        """All substructure matches as a tuple of atom-index tuples, in
        query-atom order (RDKit's keyword order: ``uniquify``,
        ``useChirality``, ``useQueryQueryMatches``, ``maxMatches``)."""
        matches = self._smarts_find(query, uniquify, maxMatches, useChirality)
        return tuple(tuple(m) for m in matches[:maxMatches])

    # -- MOL block -----------------------------------------------------------

    def ToMolBlock(self) -> str:
        return MolToMolBlock(self)

    # -- conformers ------------------------------------------------------------

    def GetNumConformers(self) -> int:
        return len(self._conformers)

    def GetConformers(self) -> tuple:
        return tuple(self._conformers)

    def GetConformer(self, id: int = -1):
        if id == -1 and self._conformers:
            return self._conformers[0]
        for conf in self._conformers:
            if conf.GetId() == id:
                return conf
        raise ValueError("Bad Conformer Id")

    def AddConformer(self, conf, assignId: bool = False) -> int:
        if assignId:
            conf.SetId(max((c.GetId() for c in self._conformers), default=-1) + 1)
        self._conformers.append(conf)
        return conf.GetId()

    def RemoveConformer(self, confId: int) -> None:
        self._conformers = [c for c in self._conformers if c.GetId() != confId]

    def RemoveAllConformers(self) -> None:
        self._conformers = []

    # -- SD properties (RDKit-compatible) ------------------------------------

    def GetProp(self, key: str, autoConvert: bool = False, default=_MISSING):
        if default is _MISSING:
            return self._mol.GetProp(key, autoConvert)
        return self._mol.GetProp(key, autoConvert, default)

    def SetProp(self, key: str, val: str) -> None:
        self._mol.SetProp(key, val)

    def HasProp(self, key: str) -> bool:
        return self._mol.HasProp(key)

    def GetPropsAsDict(self) -> dict:
        return self._mol.GetPropsAsDict()

    def GetPropNames(self) -> list:
        return self._mol.GetPropNames()

    def ClearProp(self, key: str) -> None:
        self._mol.ClearProp(key)

    def GetName(self) -> str:
        """Return the molecule title, or ``""`` when ``_Name`` is unset."""
        return self._mol.GetName()

    def SetName(self, name: str) -> None:
        """Set the molecule title through RDKit's conventional ``_Name`` property."""
        self._mol.SetName(name)

    def SetIntProp(self, key: str, val: int) -> None:
        self._mol.SetIntProp(key, val)

    def GetIntProp(self, key: str, default=_MISSING) -> int:
        if default is _MISSING:
            return self._mol.GetIntProp(key)
        return self._mol.GetIntProp(key, default)

    def SetUnsignedProp(self, key: str, val: int) -> None:
        self._mol.SetUnsignedProp(key, val)

    def GetUnsignedProp(self, key: str, default=_MISSING) -> int:
        if default is _MISSING:
            return self._mol.GetUnsignedProp(key)
        return self._mol.GetUnsignedProp(key, default)

    def SetDoubleProp(self, key: str, val: float) -> None:
        self._mol.SetDoubleProp(key, val)

    def GetDoubleProp(self, key: str, default=_MISSING) -> float:
        if default is _MISSING:
            return self._mol.GetDoubleProp(key)
        return self._mol.GetDoubleProp(key, default)

    def SetBoolProp(self, key: str, val: bool) -> None:
        self._mol.SetBoolProp(key, val)

    def GetBoolProp(self, key: str, default=_MISSING) -> bool:
        if default is _MISSING:
            return self._mol.GetBoolProp(key)
        return self._mol.GetBoolProp(key, default)

    # -- repr ----------------------------------------------------------------

    def __repr__(self) -> str:
        return f"Mol({self._mol.smiles!r})"


# ---------------------------------------------------------------------------
# RWMol — editable molecule
# ---------------------------------------------------------------------------


class RWMol:
    """RDKit-compatible editable molecule (``AddAtom``/``AddBond``/``RemoveAtom``/``RemoveBond``).

    .. note::
       Supports only the most common ``RWMol`` operations. Unlike RDKit,
       atom/bond iteration and queries (``GetAtoms``, ``GetAtomWithIdx``, …)
       are not available mid-edit — call :meth:`GetMol` first to get a
       read-only :class:`Mol` for those.
    """

    __slots__ = ("_rw",)

    def __init__(self, mol: "Mol | None" = None) -> None:
        self._rw = _ch.RWMol(mol._mol if mol is not None else None)

    def Clear(self) -> None:
        """chematic extension: reset graph, title and properties; preserve snapshots."""
        self._rw.Clear()

    def AddAtom(self, atom) -> int:
        """Add an atom given an atomic number (``int``), element symbol
        (``str``), or any object with ``GetAtomicNum()`` (e.g. an existing
        ``Atom`` from another ``Mol``). Returns the new atom's index."""
        if isinstance(atom, bool):
            raise TypeError(f"invalid atom spec: {atom!r}")
        if isinstance(atom, int):
            atomic_num = atom
        elif isinstance(atom, str):
            atomic_num = _ch.element_atomic_number(atom)
        else:
            atomic_num = atom.GetAtomicNum()
        return self._rw.AddAtom(atomic_num)

    def AddBond(self, beginAtomIdx: int, endAtomIdx: int, order: str = BondType.SINGLE) -> int:
        """Add a bond; returns the molecule's bond count after adding
        (RDKit's convention — not the new bond's own index)."""
        return self._rw.AddBond(beginAtomIdx, endAtomIdx, order)

    def RemoveAtom(self, idx: int) -> None:
        self._rw.RemoveAtom(idx)

    def RemoveBond(self, beginAtomIdx: int, endAtomIdx: int) -> None:
        self._rw.RemoveBond(beginAtomIdx, endAtomIdx)

    def GetNumAtoms(self) -> int:
        return self._rw.GetNumAtoms()

    def GetNumBonds(self) -> int:
        return self._rw.GetNumBonds()

    def GetName(self) -> str:
        return self._rw.GetName()

    def SetName(self, name: str) -> None:
        self._rw.SetName(name)

    def GetMol(self) -> "Mol":
        """Snapshot the current state into an independent, read-only ``Mol``."""
        return Mol(self._rw.GetMol())

    def __repr__(self) -> str:
        return f"RWMol({self.GetNumAtoms()} atoms, {self.GetNumBonds()} bonds)"


class _SmartsQuery:
    """Internal: stores a raw SMARTS string for substructure matching."""
    __slots__ = ("_pattern",)

    def __init__(self, pattern: str) -> None:
        self._pattern = pattern


# ---------------------------------------------------------------------------
# Module-level functions (Chem.*)
# ---------------------------------------------------------------------------

def MolFromSmiles(smi: str, sanitize: bool = True,
                  replacements: "dict | None" = None) -> Mol | None:
    """Parse SMILES, return ``Mol`` or ``None`` on failure.

    With ``sanitize=True`` (RDKit default), aromaticity is perceived so that
    Kekulé input (e.g. ``C1=CC2=CC=CC=C2C=C1``) matches aromatic SMARTS like
    ``c`` and round-trips to aromatic canonical SMILES, as in RDKit.
    ``replacements`` substitutes text before parsing, e.g. ``{"{Ph}": "c1ccccc1"}``.
    """
    try:
        for key, value in (replacements or {}).items():
            smi = smi.replace(key, value)
        mol = _ch.from_smiles(smi)
        if sanitize:
            mol = mol.apply_aromaticity("rdkit_like")
        wrapped = Mol(mol)
        wrapped._from_smiles = True
        return wrapped
    except Exception:
        return None


def MolToSmiles(
    mol: Mol,
    isomericSmiles: bool = True,
    kekuleSmiles: bool = False,
    canonical: bool = True,
    allBondsExplicit: bool = False,
    allHsExplicit: bool = False,
    rootedAtAtom: int = -1,
) -> str:
    """Return the SMILES RDKit writes for *mol*.

    Raises ``ValueError`` for a molecule RDKit's sanitization rejects.
    ``mol._mol.smiles`` is chematic's own canonical spelling.
    """
    if (isomericSmiles and not kekuleSmiles and canonical and not allBondsExplicit
            and not allHsExplicit and rootedAtAtom < 0):
        return mol._mol.rdkit_smiles
    return mol._mol.rdkit_smiles_with(
        isomeric=bool(isomericSmiles), kekule=bool(kekuleSmiles), canonical=bool(canonical),
        all_bonds_explicit=bool(allBondsExplicit), all_hs_explicit=bool(allHsExplicit),
        rooted_at_atom=None if rootedAtAtom < 0 else rootedAtAtom,
    )


def CanonSmiles(smiles: str, useChiral: int = 1) -> str:
    """RDKit-compatible convenience wrapper for canonical SMILES."""
    return MolToSmiles(MolFromSmiles(smiles), isomericSmiles=bool(useChiral))


def MolFromMolBlock(
    block: str,
    sanitize: bool = True,
    removeHs: bool = True,
) -> Mol | None:
    """Parse a MOL/SDF block string."""
    try:
        return Mol(_ch.from_mol_block(block))
    except Exception:
        return None


def MolFromMolFile(
    filename: str,
    sanitize: bool = True,
    removeHs: bool = True,
) -> Mol | None:
    """Read the first molecule from a MOL file."""
    try:
        text = open(filename).read()
        return MolFromMolBlock(text, sanitize=sanitize, removeHs=removeHs)
    except Exception:
        return None


def MolToMolBlock(
    mol: Mol,
    includeStereo: bool = True,
    confId: int = -1,
) -> str:
    """Return a MOL block string for *mol*."""
    block = mol._mol.to_mol_block()
    return _with_conformer(block, mol.GetConformer()) if mol._conformers else block



def _with_conformer(block: str, conf) -> str:
    """``block`` with the atom coordinates of ``conf``."""
    lines = block.split("\n")
    if "V2000" not in lines[3] or int(lines[3][:3]) != conf.GetNumAtoms():
        raise NotImplementedError("cannot write this conformer to a mol block")
    for i in range(conf.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        lines[4 + i] = f"{p.x:10.4f}{p.y:10.4f}{p.z:10.4f}" + lines[4 + i][30:]
    return "\n".join(lines)

def MolFromMrvBlock(
    block: str,
    sanitize: bool = True,
    removeHs: bool = True,
) -> Mol | None:
    """Parse a ChemAxon Marvin (MRV) block string.

    S-groups, polymers, reactions, multicenter bonds, query atoms/bonds,
    R-groups, enhanced stereo groups, and embedded/compressed data are
    deliberately unsupported and yield ``None``, same as any other parse
    failure -- see the ``chematic_mol::mrv`` Rust module docs for the
    full scope boundary.
    """
    try:
        return Mol(_ch.from_mrv_block(block))
    except Exception:
        return None


def MolFromMrvFile(
    filename: str,
    sanitize: bool = True,
    removeHs: bool = True,
) -> Mol | None:
    """Read the first molecule from an MRV file."""
    try:
        text = open(filename).read()
        return MolFromMrvBlock(text, sanitize=sanitize, removeHs=removeHs)
    except Exception:
        return None


def MolToMrvBlock(
    mol: Mol,
    includeStereo: bool = True,
    confId: int = -1,
    kekulize: bool = True,
    prettyPrint: bool = False,
) -> str:
    """Return an MRV block string for *mol*.

    ``confId`` must be ``-1`` -- chematic's ``Mol`` has no multi-conformer
    slot to select from (raises ``NotImplementedError`` otherwise, never
    silently ignored). ``prettyPrint`` is not implemented (output is
    always single-line; raises ``NotImplementedError`` if ``True``).
    """
    if confId != -1:
        raise NotImplementedError("MolToMrvBlock: confId is not supported")
    if prettyPrint:
        raise NotImplementedError("MolToMrvBlock: prettyPrint is not supported")
    return mol._mol.to_mrv_block(kekulize=kekulize, include_stereo=includeStereo)


def MolToMrvFile(
    mol: Mol,
    filename: str,
    includeStereo: bool = True,
    confId: int = -1,
    kekulize: bool = True,
    prettyPrint: bool = False,
) -> None:
    """Write *mol* to an MRV file."""
    block = MolToMrvBlock(
        mol,
        includeStereo=includeStereo,
        confId=confId,
        kekulize=kekulize,
        prettyPrint=prettyPrint,
    )
    with open(filename, "w") as f:
        f.write(block)


def MolFromSmarts(pattern: str) -> _SmartsQuery:
    """Parse a SMARTS pattern for use with ``HasSubstructMatch``."""
    return _SmartsQuery(pattern)


def _edit_query(query):
    if isinstance(query, _SmartsQuery):
        return query._pattern
    if isinstance(query, Mol):
        return query._mol
    if isinstance(query, str):
        return query
    raise TypeError("query must be a Mol, a MolFromSmarts query or SMARTS text")


def DeleteSubstructs(mol: Mol, query, onlyFrags: bool = False, useChirality: bool = False) -> Mol:
    """``Chem.DeleteSubstructs``: remove the atoms of every unique match."""
    return Mol(_ch.delete_substructs(mol._mol, _edit_query(query), onlyFrags, useChirality))


def ReplaceSubstructs(mol: Mol, query, replacement: Mol, replaceAll: bool = False,
                      replacementConnectionPoint: int = 0,
                      useChirality: bool = False) -> tuple:
    """``Chem.ReplaceSubstructs``: tuple of products, one per unique match
    (one product when ``replaceAll``). Unlike RDKit, a stereocentre next to a
    replaced atom keeps its configuration."""
    return tuple(Mol(m) for m in _ch.replace_substructs(
        mol._mol, _edit_query(query), replacement._mol, replaceAll,
        replacementConnectionPoint, useChirality))


def ReplaceSidechains(mol: Mol, coreQuery, useChirality: bool = False) -> Mol | None:
    """``Chem.ReplaceSidechains``: core with ``[n*]`` attachment dummies, or ``None``."""
    out = _ch.replace_sidechains(mol._mol, _edit_query(coreQuery), useChirality)
    return Mol(out) if out is not None else None


def SanitizeMol(mol: Mol) -> None:
    """No-op: chematic sanitizes on parse."""


def Kekulize(mol: Mol, clearAromaticFlags: bool = False) -> None:
    """No-op: chematic kekulizes on demand internally."""


def RenumberAtoms(mol: Mol, newOrder) -> Mol:
    """Copy with newOrder[new_index] = old_index, preserving stereo and properties.

    Bond indices stay fixed. External coordinate/atom arrays must be reordered
    separately; this wrapper does not store conformers.
    """
    return Mol(mol._mol.renumber_atoms(newOrder))


def GetAdjacencyMatrix(
    mol: Mol,
    useBO: bool = False,
    emptyVal: SupportsIndex = 0,
    force: bool = False,
    prefix: str = "",
) -> _AdjacencyMatrix:
    """Return a checked int32 binary or float64 bond-weighted NumPy matrix.

    Args:
        mol: A compatibility Mol. Native preparation must retain its indices.
        useBO: Use endpoint bond contributions (aromatic 1.5, dative asymmetric).
        emptyVal: Only integer zero is supported; nonzero byte fills are refused.
        force: Both bool values calculate a fresh independent result.
        prefix: Only the empty string is supported; there is no matrix cache.

    Raises:
        TypeError: Wrong Mol, flag, integer or identifier types.
        ValueError: Native unsupported graph, changed indices, nonzero fill,
            or input beyond 1024 atoms / native adjacency bond limits.
        NotImplementedError: Nonempty cache prefix.
    """
    if not isinstance(mol, Mol):
        raise TypeError("mol must be a chematic.rdkit_compat.Mol")
    return _adjacency_matrix(mol._mol, useBO, emptyVal, force, prefix)


def GetDistanceMatrix(
    mol: Mol,
    useBO: bool = False,
    useAtomWts: bool = False,
    force: bool = False,
    prefix: str = "",
) -> _DistanceMatrix:
    """Return a checked float64 NumPy topological distance matrix.

    Args:
        mol: A compatibility Mol. Native preparation must retain its indices.
        useBO: Reciprocal bond-order edge lengths, aromatic edges 2/3.
        useAtomWts: Set diagonal values to 6 / atomic number.
        force: Both bool values calculate a fresh independent result.
        prefix: Only the empty string is supported; there is no matrix cache.

    Disconnected distances use the native RDKit profile's 1e8 sentinel.
    Empty molecules return shape (0, 0). Native model errors or more than
    1024 input atoms raise ValueError; unsupported cache prefixes raise
    NotImplementedError, and wrong argument types raise TypeError.
    """
    if not isinstance(mol, Mol):
        raise TypeError("mol must be a chematic.rdkit_compat.Mol")
    return _distance_matrix(mol._mol, useBO, useAtomWts, force, prefix)


def AddHs(mol: Mol, addCoords: bool = False) -> Mol:
    """Return a new ``Mol`` with explicit hydrogens added."""
    return Mol(mol._mol.add_hydrogens())


def RemoveHs(mol: Mol) -> Mol:
    """Return a new ``Mol`` with explicit hydrogens removed. Conformers keep the
    coordinates of the remaining atoms."""
    out = Mol(mol._mol.remove_hydrogens())
    if mol._conformers:
        kept = mol._mol._atoms_kept_by_remove_hydrogens()
        for conf in mol._conformers:
            copy = Conformer._from([conf._xyz[i] for i in kept], conf.Is3D())
            copy.SetId(conf.GetId())
            out.AddConformer(copy)
    return out


# ---------------------------------------------------------------------------
# SDMolSupplier — streaming SDF reader
# ---------------------------------------------------------------------------

class SDMolSupplier:
    """Iterate over molecules in an SDF file, yielding ``Mol | None``.

    SD properties are attached to each molecule and accessible via
    ``GetProp`` / ``GetPropsAsDict``.

    .. note::
       ``__len__`` performs an O(n) file scan. Avoid in hot loops.
    """

    def __init__(
        self,
        filename: str,
        sanitize: bool = True,
        removeHs: bool = True,
    ) -> None:
        self._filename = filename
        self._sanitize = sanitize
        self._removeHs = removeHs
        self._index = None
        self._index_identity = None

    def __iter__(self):
        # Use chematic.SDMolSupplier which propagates SD props onto mol.props
        sup = _ch.SDMolSupplier(
            self._filename,
            sanitize=self._sanitize,
            removeHs=self._removeHs,
            strictParsing=False,
        )
        for mol in sup:
            yield Mol(mol) if mol is not None else None

    def __len__(self) -> int:
        # ponytail: O(n) scan; document limitation
        return sum(1 for _ in _ch.iter_sdf(self._filename))

    def __getitem__(self, i: int):
        """Return one record using a lazily constructed file index."""
        from . import _supplier_index

        if i < 0:
            raise IndexError(i)
        if not isinstance(i, int):
            for j, mol in enumerate(self):
                if j == i:
                    return mol
            raise IndexError(i)
        identity = _supplier_index.identity(self._filename)
        if self._index is None or identity != self._index_identity:
            _ch.SDMolSupplier(self._filename, sanitize=self._sanitize,
                              removeHs=self._removeHs, strictParsing=False)
            try:
                index = _ch.SdfDataset(self._filename)
            except (ValueError, OSError):
                # Preserve streaming behavior if a later record exceeds index limits.
                for j, mol in enumerate(self):
                    if j == i:
                        return mol
                raise IndexError(i)
            if identity != _supplier_index.identity(self._filename):
                for j, mol in enumerate(self):
                    if j == i:
                        return mol
                raise IndexError(i)
            self._index = index
            self._index_identity = identity
        if i >= len(self._index):
            raise IndexError(i)
        mol = self._index._supplier_record(i)
        return Mol(mol) if mol is not None else None

    def __enter__(self) -> "SDMolSupplier":
        return self

    def __exit__(self, *args) -> None:
        pass


# ---------------------------------------------------------------------------
# ForwardSDMolSupplier — binary stream SDF reader
# ---------------------------------------------------------------------------

class ForwardSDMolSupplier:
    """Forward-only SDF iterator over a binary ``read(size)`` source.

    The source is retained and never closed. Missing/non-callable ``read``
    raises ValueError at construction; read exceptions propagate unchanged.
    ``sanitize`` and ``removeHs`` are compatibility no-ops. Text-mode streams
    are rejected on first read. No random access or restart is provided.
    """

    def __init__(self, fileobj: object, sanitize: bool = True,
                 removeHs: bool = True, strictParsing: bool = True) -> None:
        self._supplier = _ch.ForwardSDMolSupplier(
            fileobj, sanitize=sanitize, removeHs=removeHs,
            strictParsing=strictParsing,
        )

    def __iter__(self):
        return self

    def __next__(self):
        mol = next(self._supplier)
        return Mol(mol) if mol is not None else None


# ---------------------------------------------------------------------------
# SDWriter — streaming SDF writer
# ---------------------------------------------------------------------------

class SDWriter:
    """Write molecules to an SDF file, one record at a time.

    SD properties set on the molecule are written as SD data fields.
    Use ``SetProps`` to restrict which fields are written.

    Supports context-manager protocol::

        with SDWriter("out.sdf") as w:
            w.write(mol)
    """

    def __init__(self, filename: str) -> None:
        self._writer = _ch.SDWriter(filename)

    def write(self, mol: Mol, confId: int = -1) -> None:
        """Append *mol* as an SDF record including its SD properties."""
        self._writer.write(mol._mol)

    def SetProps(self, props) -> None:
        """Restrict which SD properties are written (list of key names)."""
        self._writer.SetProps(list(props))

    def SetKekulize(self, val: bool) -> None:
        """No-op: chematic does not need explicit kekulization."""
        self._writer.SetKekulize(val)

    def SetForceV3000(self, val: bool) -> None:
        """No-op: V3000 output is not yet supported."""
        self._writer.SetForceV3000(val)

    def flush(self) -> None:
        self._writer.flush()

    def close(self) -> None:
        self._writer.close()

    def __enter__(self) -> "SDWriter":
        return self

    def __exit__(self, *args) -> None:
        self.close()


# ---------------------------------------------------------------------------
# SmilesMolSupplier — read molecules from a SMILES file
# ---------------------------------------------------------------------------

class SmilesMolSupplier:
    """Read molecules from a SMILES table file (RDKit-compatible).

    Thin wrapper over :class:`chematic.SmilesMolSupplier`, the Rust-backed
    streaming reader in ``chematic-mol::smiles_table`` (a source-cited port
    of RDKit's own ``SmilesMolSupplier`` semantics) -- this class does not
    implement any parsing itself, unlike an earlier version of this wrapper
    which loaded the whole file into memory in pure Python.

    Yields ``Mol | None`` (``None`` on a malformed row), like RDKit.

    .. note::
       ``__len__`` scans the file. Random access builds a lazy byte-offset
       index and refreshes it when the source file changes. Unsupported input
       framing uses the streaming reader.
    """

    def __init__(
        self,
        filename: str,
        delimiter: str = " ",
        smilesColumn: int = 0,
        nameColumn: int = 1,
        titleLine: bool = True,
        sanitize: bool = True,
    ) -> None:
        self._filename = filename
        self._delimiter = delimiter
        self._smiles_col = smilesColumn
        self._name_col = nameColumn
        self._title_line = titleLine
        self._sanitize = sanitize

    def __iter__(self):
        sup = _ch.SmilesMolSupplier(
            self._filename,
            delimiter=self._delimiter,
            smilesColumn=self._smiles_col,
            nameColumn=self._name_col,
            titleLine=self._title_line,
            sanitize=self._sanitize,
        )
        for mol in sup:
            yield Mol(mol) if mol is not None else None

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def __getitem__(self, i: int):
        from . import _supplier_index

        if i < 0:
            raise IndexError(i)
        if not isinstance(i, int):
            for j, mol in enumerate(self):
                if j == i:
                    return mol
            raise IndexError(i)
        stamp = _supplier_index.identity(self._filename)
        if getattr(self, '_index_identity', None) != stamp:
            _ch.SmilesMolSupplier(self._filename, delimiter=self._delimiter,
                                   smilesColumn=self._smiles_col, nameColumn=self._name_col,
                                   titleLine=self._title_line, sanitize=self._sanitize)
            self._index = _supplier_index.offsets(self._filename, 'smi', self._title_line)
            self._index_identity = stamp if _supplier_index.identity(self._filename) == stamp else None
            if self._index_identity is None:
                self._index = None
        if self._index is None:
            for j, mol in enumerate(self):
                if j == i:
                    return mol
            raise IndexError(i)
        positions, header = self._index
        if i >= len(positions) // 2:
            raise IndexError(i)
        payload = _supplier_index.read(self._filename, positions[2 * i:2 * i + 2])
        mol = _native._supplier_smiles_record(header + payload, self._delimiter, self._smiles_col, self._name_col, self._title_line)
        return Mol(mol) if mol is not None else None


# ---------------------------------------------------------------------------
# SmilesWriter — write molecules as a SMILES/CSV file
# ---------------------------------------------------------------------------

class SmilesWriter:
    """Write molecules as a delimited SMILES table file (RDKit-compatible).

    Thin wrapper over :class:`chematic.SmilesWriter`. Columns: SMILES + name
    + any properties set via ``SetProps``. Supports the context-manager
    protocol.

    ``isomericSmiles=False`` and ``kekuleSmiles=True`` raise
    ``NotImplementedError`` -- chematic has no non-isomeric or Kekule-form
    SMILES writer at present.
    """

    def __init__(
        self,
        filename: str,
        delimiter: str = " ",
        nameHeader: str = "Name",
        includeHeader: bool = True,
        isomericSmiles: bool = True,
        kekuleSmiles: bool = False,
    ) -> None:
        self._writer = _ch.SmilesWriter(
            filename,
            delimiter=delimiter,
            nameHeader=nameHeader,
            includeHeader=includeHeader,
            isomericSmiles=isomericSmiles,
            kekuleSmiles=kekuleSmiles,
        )

    def write(self, mol: Mol) -> None:
        self._writer._write_with_smiles(mol._mol, MolToSmiles(mol))

    def SetProps(self, props) -> None:
        """Restrict (and order) which properties are written as extra columns."""
        self._writer.SetProps(list(props))

    def flush(self) -> None:
        self._writer.flush()

    def close(self) -> None:
        self._writer.close()

    def __enter__(self) -> "SmilesWriter":
        return self

    def __exit__(self, *args) -> None:
        self.close()


# ---------------------------------------------------------------------------
# TDTMolSupplier / TDTWriter — Daylight Tagged Data file I/O
# ---------------------------------------------------------------------------

class TDTMolSupplier:
    """Read molecules from a Daylight TDT file (RDKit-compatible).

    Thin wrapper over :class:`chematic.TDTMolSupplier`. ``nameRecord``
    defaults to ``"NAME"`` here, not RDKit's own ``""`` default -- see
    ``chematic.TDTMolSupplier``'s doc comment for why. ``confId2D``/
    ``confId3D`` >= 0 raise ``NotImplementedError`` (chematic's Python
    ``Mol`` wrapper has no coordinate-carrying slot yet).
    """

    def __init__(
        self,
        filename: str,
        nameRecord: str = "NAME",
        confId2D: int = -1,
        confId3D: int = -1,
        sanitize: bool = True,
    ) -> None:
        self._filename = filename
        self._name_record = nameRecord
        self._conf_id_2d = confId2D
        self._conf_id_3d = confId3D
        self._sanitize = sanitize

    def __iter__(self):
        sup = _ch.TDTMolSupplier(
            self._filename,
            nameRecord=self._name_record,
            confId2D=self._conf_id_2d,
            confId3D=self._conf_id_3d,
            sanitize=self._sanitize,
        )
        for mol in sup:
            yield Mol(mol) if mol is not None else None

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def __getitem__(self, i: int):
        from . import _supplier_index

        if i < 0:
            raise IndexError(i)
        if not isinstance(i, int):
            for j, mol in enumerate(self):
                if j == i:
                    return mol
            raise IndexError(i)
        stamp = _supplier_index.identity(self._filename)
        if getattr(self, '_index_identity', None) != stamp:
            _ch.TDTMolSupplier(self._filename, nameRecord=self._name_record,
                               confId2D=self._conf_id_2d, confId3D=self._conf_id_3d,
                               sanitize=self._sanitize)
            self._index = _supplier_index.offsets(self._filename, 'tdt', False)
            self._index_identity = stamp if _supplier_index.identity(self._filename) == stamp else None
            if self._index_identity is None:
                self._index = None
        if self._index is None:
            for j, mol in enumerate(self):
                if j == i:
                    return mol
            raise IndexError(i)
        positions, header = self._index
        if i >= len(positions) // 2:
            raise IndexError(i)
        payload = _supplier_index.read(self._filename, positions[2 * i:2 * i + 2])
        mol = _native._supplier_tdt_record(payload, self._name_record)
        return Mol(mol) if mol is not None else None


class TDTWriter:
    """Write molecules to a Daylight TDT file (RDKit-compatible).

    Thin wrapper over :class:`chematic.TDTWriter`. Only name + properties
    round-trip through this binding at present -- see
    ``chematic.TDTWriter``'s doc comment.
    """

    def __init__(self, filename: str) -> None:
        self._writer = _ch.TDTWriter(filename)

    def write(self, mol: Mol) -> None:
        self._writer._write_with_smiles(mol._mol, MolToSmiles(mol))

    def SetProps(self, props) -> None:
        """Restrict (and order) which properties are written."""
        self._writer.SetProps(list(props))

    def SetWriteNames(self, val: bool) -> None:
        self._writer.SetWriteNames(val)

    def SetWrite2D(self, val: bool) -> None:
        """No visible effect at present -- see the class doc comment."""
        self._writer.SetWrite2D(val)

    def SetNumDigits(self, n: int) -> None:
        self._writer.SetNumDigits(n)

    def NumMols(self) -> int:
        return self._writer.NumMols()

    def flush(self) -> None:
        self._writer.flush()

    def close(self) -> None:
        self._writer.close()

    def __enter__(self) -> "TDTWriter":
        return self

    def __exit__(self, *args) -> None:
        self.close()


_PROTIUM_MASS = 1.00782503223


def _exact_hydrogen_mass(atom: "Atom") -> float:
    return atom.GetMass() if atom.GetIsotope() else _PROTIUM_MASS


def _heavy_only(mol: Mol, total: float, implicit_mass: float, atom_mass) -> float:
    """``total`` less every hydrogen, written as an atom or implicit."""
    for atom in mol.GetAtoms():
        total -= atom.GetTotalNumHs() * implicit_mass
        if atom.GetAtomicNum() == 1:
            total -= atom_mass(atom)
    return total


# ---------------------------------------------------------------------------
# Descriptors namespace
# ---------------------------------------------------------------------------

class Descriptors:
    """Mirrors ``rdkit.Chem.Descriptors``."""

    @staticmethod
    def MolWt(mol: Mol, onlyHeavy: bool = False) -> float:
        if onlyHeavy:
            return _heavy_only(mol, mol._descriptors()["MolWt"], _ATOMIC_WEIGHTS[1],
                               lambda atom: atom.GetMass())
        return mol._descriptors()["MolWt"]

    @staticmethod
    def ExactMolWt(mol: Mol, onlyHeavy: bool = False) -> float:
        if onlyHeavy:
            return _heavy_only(mol, mol._mol.exact_mass, _PROTIUM_MASS, _exact_hydrogen_mass)
        return mol._mol.exact_mass

    @staticmethod
    def MolLogP(mol: Mol) -> float:
        return mol._mol.logp

    @staticmethod
    def TPSA(mol: Mol, force: bool = False, includeSandP: bool = False) -> float:
        return mol._mol.tpsa_including_s_and_p if includeSandP else mol._mol.tpsa

    @staticmethod
    def NumHDonors(mol: Mol) -> int:
        return mol._mol.hbd

    @staticmethod
    def NumHAcceptors(mol: Mol) -> int:
        return mol._mol.hba

    @staticmethod
    def NumRotatableBonds(mol: Mol) -> int:
        return mol._mol.rotatable_bonds

    @staticmethod
    def NumHeavyAtoms(mol: Mol) -> int:
        return mol._mol.heavy_atoms

    @staticmethod
    def FractionCSP3(mol: Mol) -> float:
        return mol._mol.fsp3

    @staticmethod
    def MolMR(mol: Mol) -> float:
        return mol._mol.molar_refractivity


# ---------------------------------------------------------------------------
# rdMolDescriptors namespace
# ---------------------------------------------------------------------------

class rdMolDescriptors:
    """Mirrors ``rdkit.Chem.rdMolDescriptors``."""

    @staticmethod
    def CalcTPSA(mol: Mol, force: bool = False, includeSandP: bool = False) -> float:
        return mol._mol.tpsa_including_s_and_p if includeSandP else mol._mol.tpsa

    @staticmethod
    def CalcNumHBA(mol: Mol) -> int:
        return mol._mol.rdkit_hba

    @staticmethod
    def CalcNumHBD(mol: Mol) -> int:
        return mol._mol.hbd

    @staticmethod
    def CalcNumAtomStereoCenters(mol: Mol) -> int:
        return mol._mol.num_stereocenters

    @staticmethod
    def CalcNumRotatableBonds(mol: Mol) -> int:
        return mol._mol.rotatable_bonds

    @staticmethod
    def CalcNumHeavyAtoms(mol: Mol) -> int:
        return mol._mol.heavy_atoms

    @staticmethod
    def CalcExactMolWt(mol: Mol, onlyHeavy: bool = False) -> float:
        return Descriptors.ExactMolWt(mol, onlyHeavy)

    @staticmethod
    def CalcFractionCSP3(mol: Mol) -> float:
        return mol._mol.fsp3

    @staticmethod
    def CalcNumAromaticRings(mol: Mol) -> int:
        return int(mol._descriptors()["NumAromaticRings"])

    @staticmethod
    def CalcNumRings(mol: Mol) -> int:
        return int(mol._descriptors()["RingCount"])

    @staticmethod
    def CalcNumSpiroAtoms(mol: Mol) -> int:
        return mol._mol.num_spiro_atoms

    @staticmethod
    def CalcNumBridgeheadAtoms(mol: Mol) -> int:
        return mol._mol.num_bridgehead_atoms

    @staticmethod
    def CalcNumAmideBonds(mol: Mol) -> int:
        return mol._mol.num_amide_bonds

    @staticmethod
    def CalcNumHeteroatoms(mol: Mol) -> int:
        return mol._mol.num_heteroatoms

    @staticmethod
    def GetMorganFingerprintAsBitVect(
        mol: Mol,
        radius: int,
        nBits: int = 2048,
        useChirality: bool = False,
        useFeatures: bool = False,
        useBondTypes: bool = True,
        bitInfo=None,
        **kwargs,
    ) -> "ExplicitBitVect":
        """Return RDKit's Morgan (or feature Morgan, with ``useFeatures=True``)
        fingerprint as ExplicitBitVect, with RDKit's bit positions.

        From 1.4.0 the bits equal RDKit 2026.09.3's
        ``GetMorganGenerator(radius, fpSize, includeChirality)`` (and its
        feature-invariant variant). Before 1.4.0 this returned chematic's own
        ECFP bits: fingerprints stored from 1.3 must be recomputed, or generated
        with ``Mol.ecfp4()`` / ``ecfp6()`` / ``fcfp4()``, which keep those bits.

        ``radius`` must be 0, 1, 2 or 3 and ``nBits`` 128, 256, 512, 1024 or
        2048, the combinations checked against RDKit; anything else raises
        ``ValueError``. When ``bitInfo`` is a dict it is filled with RDKit's
        ``{bit: ((atom_idx, radius), ...)}`` (not supported with
        ``useFeatures=True``).
        """
        if not useBondTypes:
            raise NotImplementedError("useBondTypes=False is not supported")
        if kwargs:
            raise TypeError(f"Unsupported keyword arguments: {sorted(kwargs)}")
        if nBits <= 0:
            raise ValueError(f"nBits must be positive, got {nBits}")
        if bitInfo is not None and useFeatures:
            raise NotImplementedError("bitInfo with useFeatures is not supported")
        inner = mol._mol
        if useFeatures:
            raw = inner.rdkit_fcfp(radius, nBits, useChirality)
        else:
            raw = inner.rdkit_ecfp_config(radius, nBits, useChirality, False)
        if bitInfo is not None:
            bitInfo.clear()
            for bit, pairs in inner.rdkit_morgan_bit_info(radius, nBits, useChirality).items():
                bitInfo[bit] = tuple(tuple(p) for p in pairs)
        return ExplicitBitVect._from_bytes(bytes(raw), nBits)


class AllChem:
    """Common ``rdkit.Chem.AllChem`` entry points backed by chematic.

    The namespace intentionally exposes only operations with a faithful
    chematic implementation, including ETKDGv3 embedding, MMFF and UFF
    optimization and RMSD alignment.
    """

    DeleteSubstructs = staticmethod(DeleteSubstructs)
    ReplaceSubstructs = staticmethod(ReplaceSubstructs)
    ReplaceSidechains = staticmethod(ReplaceSidechains)

    @staticmethod
    def GetMorganFingerprintAsBitVect(mol: Mol, radius: int, nBits: int = 2048,
                                      useChirality: bool = False,
                                      useFeatures: bool = False, **kwargs):
        return rdMolDescriptors.GetMorganFingerprintAsBitVect(
            mol, radius, nBits=nBits, useChirality=useChirality,
            useFeatures=useFeatures, **kwargs
        )


def _packed(mol: Mol, method: str) -> ExplicitBitVect:
    raw = getattr(mol._mol, method)()
    return ExplicitBitVect._from_bytes(bytes(raw), len(raw) * 8)


def _from_array(mol: Mol, method: str) -> ExplicitBitVect:
    array = getattr(mol._mol, method)()
    vector = ExplicitBitVect(len(array))
    for bit in array.nonzero()[0]:
        vector.SetBit(int(bit))
    return vector


def _only(name: str, value, default) -> None:
    if value != default:
        raise NotImplementedError(f"only {name}={default!r} is supported")


def _bits(raw: bytes, nbits: int) -> ExplicitBitVect:
    return ExplicitBitVect._from_bytes(bytes(raw), nbits)


def RDKFingerprint(mol: Mol, minPath: int = 1, maxPath: int = 7, fpSize: int = 2048,
                   nBitsPerHash: int = 2, useHs: bool = True, branchedPaths: bool = True,
                   useBondOrder: bool = True, atomInvariants=None,
                   fromAtoms=None) -> ExplicitBitVect:
    """RDKit's topological (RDK) fingerprint."""
    options = (minPath, maxPath, fpSize, nBitsPerHash, useHs, branchedPaths, useBondOrder)
    if options == (1, 7, 2048, 2, True, True, True) and not atomInvariants and not fromAtoms:
        return _packed(mol, "rdkit_rdk_fp")
    raw, _, _ = mol._mol.rdkit_rdk_config_detail(
        min_path=minPath, max_path=maxPath, nbits=fpSize, bits_per_feature=nBitsPerHash,
        use_hs=useHs, branched_paths=branchedPaths, use_bond_order=useBondOrder,
        atom_invariants=list(atomInvariants) if atomInvariants else None,
        from_atoms=list(fromAtoms) if fromAtoms else None,
    )
    return _bits(raw, fpSize)


def _maccs_keys(mol: Mol) -> ExplicitBitVect:
    """RDKit's 167-bit MACCS keys (bit 0 is never set)."""
    packed = mol._mol.maccs()
    bits = int.from_bytes(bytes(packed), "little") << 1
    return ExplicitBitVect._from_bytes(bits.to_bytes(21, "little"), 167)


class MACCSkeys:
    """Mirrors ``rdkit.Chem.MACCSkeys``."""

    GenMACCSKeys = staticmethod(_maccs_keys)


def _atom_pair_bits(mol: Mol, nBits: int = 2048, minLength: int = 1, maxLength: int = 30,
                    includeChirality: bool = False) -> ExplicitBitVect:
    if (nBits, minLength, maxLength, includeChirality) == (2048, 1, 30, False):
        return _from_array(mol, "rdkit_atom_pair_fp_numpy")
    raw, _, _ = mol._mol.rdkit_atom_pair_config_detail(
        nbits=nBits, min_distance=minLength, max_distance=maxLength,
        include_chirality=includeChirality)
    return _bits(raw, nBits)


def _torsion_bits(mol: Mol, nBits: int = 2048, targetSize: int = 4,
                  includeChirality: bool = False) -> ExplicitBitVect:
    if (nBits, targetSize, includeChirality) == (2048, 4, False):
        return _from_array(mol, "rdkit_torsion_fp_numpy")
    raw, _, _ = mol._mol.rdkit_torsion_config_detail(
        atom_count=targetSize, nbits=nBits, include_chirality=includeChirality)
    return _bits(raw, nBits)


class _Generator:
    """A fingerprint generator with RDKit's ``FingerprintGenerator`` methods."""

    __slots__ = ("_size",)

    def _bit_fingerprint(self, mol: Mol) -> ExplicitBitVect:
        raise NotImplementedError

    def _folded_counts(self, mol: Mol) -> dict:
        raise NotImplementedError

    def _sparse_counts(self, mol: Mol) -> "tuple[int, dict]":
        raise NotImplementedError

    @staticmethod
    def _check(additionalOutput) -> None:
        if additionalOutput is not None:
            raise NotImplementedError("AdditionalOutput is not supported")

    def GetFingerprint(self, mol: Mol, additionalOutput=None) -> ExplicitBitVect:
        self._check(additionalOutput)
        return self._bit_fingerprint(mol)

    def GetFingerprintAsNumPy(self, mol: Mol, additionalOutput=None) -> "np.ndarray":
        return DataStructs.ConvertToNumpyArray(self.GetFingerprint(mol, additionalOutput))

    def GetCountFingerprint(self, mol: Mol, additionalOutput=None) -> SparseIntVect:
        self._check(additionalOutput)
        return SparseIntVect(self._size, self._folded_counts(mol))

    def GetCountFingerprintAsNumPy(self, mol: Mol, additionalOutput=None) -> "np.ndarray":
        import numpy as np

        array = np.zeros(self._size, dtype=np.uint32)
        for bit, count in self.GetCountFingerprint(mol, additionalOutput).GetNonzeroElements().items():
            array[bit] = count
        return array

    def GetSparseCountFingerprint(self, mol: Mol, additionalOutput=None) -> SparseIntVect:
        self._check(additionalOutput)
        return SparseIntVect(*self._sparse_counts(mol))


class _MorganGenerator(_Generator):
    __slots__ = ("_radius", "_chirality", "_features", "_simulate")

    def __init__(self, radius: int, fpSize: int, includeChirality: bool,
                 useFeatures: bool, countSimulation: bool = False):
        if radius < 0:
            raise ValueError("radius must be non-negative")
        if fpSize <= 0:
            raise ValueError("fpSize must be positive")
        self._radius, self._size = radius, fpSize
        self._chirality, self._features = includeChirality, useFeatures
        self._simulate = countSimulation

    def _bit_fingerprint(self, mol: Mol) -> ExplicitBitVect:
        if self._simulate:
            raw = mol._mol.rdkit_ecfp_config(self._radius, self._size, self._chirality, True)
            return _bits(raw, self._size)
        return rdMolDescriptors.GetMorganFingerprintAsBitVect(
            mol, self._radius, nBits=self._size,
            useChirality=self._chirality, useFeatures=self._features)

    def _sparse(self, mol: Mol) -> dict:
        if self._features:
            raise NotImplementedError("feature Morgan counts are not supported")
        return dict(mol._mol.rdkit_morgan_sparse_counts(self._radius, self._chirality))

    def _folded_counts(self, mol: Mol) -> dict:
        folded: dict = {}
        for identifier, count in self._sparse(mol).items():
            bit = identifier % self._size
            folded[bit] = folded.get(bit, 0) + count
        return folded

    def _sparse_counts(self, mol: Mol) -> tuple:
        return (1 << 64) - 1, self._sparse(mol)


class _DetailGenerator(_Generator):
    """A generator backed by a native ``*_config_detail`` method."""

    __slots__ = ("_method", "_options", "_sparse_length")

    def __init__(self, method: str, options: dict, fpSize: int, sparse_length: int):
        self._method, self._options = method, options
        self._size, self._sparse_length = fpSize, sparse_length

    def _detail(self, mol: Mol):
        return getattr(mol._mol, self._method)(nbits=self._size, **self._options)

    def _bit_fingerprint(self, mol: Mol) -> ExplicitBitVect:
        return _bits(self._detail(mol)[0], self._size)

    def _folded_counts(self, mol: Mol) -> dict:
        return dict(self._detail(mol)[1])

    def _sparse_counts(self, mol: Mol) -> tuple:
        return self._sparse_length, dict(self._detail(mol)[2])


def _bounds(countBounds):
    return None if countBounds is None else list(countBounds)


class rdFingerprintGenerator:
    """Mirrors ``rdkit.Chem.rdFingerprintGenerator``'s generators."""

    @staticmethod
    def GetAtomPairGenerator(minDistance: int = 1, maxDistance: int = 30,
                             includeChirality: bool = False, use2D: bool = True,
                             countSimulation: bool = True, countBounds=None,
                             fpSize: int = 2048):
        _only("use2D", use2D, True)
        options = dict(min_distance=minDistance, max_distance=maxDistance,
                       include_chirality=includeChirality,
                       count_simulation=countSimulation, count_bounds=_bounds(countBounds))
        return _DetailGenerator("rdkit_atom_pair_config_detail", options, fpSize,
                                1 << (27 if includeChirality else 23))

    @staticmethod
    def GetTopologicalTorsionGenerator(includeChirality: bool = False,
                                       torsionAtomCount: int = 4,
                                       countSimulation: bool = True, countBounds=None,
                                       fpSize: int = 2048):
        options = dict(atom_count=torsionAtomCount, include_chirality=includeChirality,
                       count_simulation=countSimulation, count_bounds=_bounds(countBounds))
        width = (11 if includeChirality else 9) * torsionAtomCount
        return _DetailGenerator("rdkit_torsion_config_detail", options, fpSize, 1 << width)

    @staticmethod
    def GetRDKitFPGenerator(minPath: int = 1, maxPath: int = 7, useHs: bool = True,
                            branchedPaths: bool = True, useBondOrder: bool = True,
                            countSimulation: bool = False, countBounds=None,
                            fpSize: int = 2048, numBitsPerFeature: int = 2):
        options = dict(min_path=minPath, max_path=maxPath, use_hs=useHs,
                       branched_paths=branchedPaths, use_bond_order=useBondOrder,
                       count_simulation=countSimulation, count_bounds=_bounds(countBounds),
                       bits_per_feature=numBitsPerFeature)
        return _DetailGenerator("rdkit_rdk_config_detail", options, fpSize, (1 << 64) - 1)

    @staticmethod
    def GetMorganGenerator(radius: int = 3, countSimulation: bool = False,
                           includeChirality: bool = False,
                           useBondTypes: bool = True,
                           onlyNonzeroInvariants: bool = False,
                           includeRedundantEnvironments: bool = False,
                           fpSize: int = 2048):
        if not useBondTypes:
            raise NotImplementedError("useBondTypes=False is not supported")
        if onlyNonzeroInvariants or includeRedundantEnvironments:
            raise NotImplementedError(
                "onlyNonzeroInvariants/includeRedundantEnvironments are not supported"
            )
        return _MorganGenerator(radius, fpSize, includeChirality, False, countSimulation)


# ---------------------------------------------------------------------------
# pyAvalonTools namespace (mirrors rdkit.Avalon.pyAvalonTools import path)
# ---------------------------------------------------------------------------

class pyAvalonTools:
    """Mirrors ``rdkit.Avalon.pyAvalonTools``."""

    @staticmethod
    def GetAvalonFP(
        mol: Mol,
        nBits: int = 512,
        isQuery: bool = False,
        resetVect: bool = False,
        bitFlags: int = 15761407,
    ) -> "ExplicitBitVect":
        """Return RDKit's Avalon fingerprint as ExplicitBitVect.

        Bit-identical to ``rdkit.Avalon.pyAvalonTools.GetAvalonFP`` for the
        default ``bitFlags`` with ``isQuery=False`` (see
        :meth:`chematic.Mol.rdkit_avalon_fp`). As in RDKit, when ``nBits`` is
        not a multiple of 8 only the first ``nBits // 8`` bytes carry bits.
        """
        if isQuery or bitFlags != 15761407:
            raise NotImplementedError(
                "only the default bitFlags with isQuery=False are supported"
            )
        if nBits <= 0:
            raise ValueError(f"nBits must be positive, got {nBits}")
        raw = bytes(mol._mol.rdkit_avalon_fp(nBits))
        raw += bytes((nBits + 7) // 8 - len(raw))
        return ExplicitBitVect._from_bytes(raw, nBits)


def _result(similarity: float, return_distance: bool) -> float:
    return 1.0 - similarity if return_distance else similarity


def _check_widths(fp1, fp2) -> None:
    if fp1.GetNumBits() != fp2.GetNumBits():
        raise ValueError("fingerprints must have the same number of bits")


def _tanimoto(a: bytes, b: bytes) -> float:
    """``chematic.tanimoto``, but 0 for two empty vectors, as in RDKit."""
    if not any(a) and not any(b):
        return 0.0
    return _ch.tanimoto(a, b)


def _on_counts(fp1, fp2) -> tuple:
    """``(on bits of fp1, on bits of fp2, common on bits)`` of equal-width vectors."""
    if fp1.GetNumBits() != fp2.GetNumBits():
        raise ValueError("fingerprints must have the same number of bits")
    x = int.from_bytes(_fp_bytes(fp1), "little")
    y = int.from_bytes(_fp_bytes(fp2), "little")
    return x.bit_count(), y.bit_count(), (x & y).bit_count()


# ---------------------------------------------------------------------------
# DataStructs namespace
# ---------------------------------------------------------------------------

class DataStructs:
    """Mirrors selected ``rdkit.DataStructs`` operations."""

    ExplicitBitVect = ExplicitBitVect

    @staticmethod
    def FoldToTargetDensity(fp, density=0.3, minLength=64):
        """OR-fold with the corrected RDKit #9715 stopping conditions.

        Supports this adapter's ExplicitBitVect, up to 1048576 bits. The
        result is a new independent vector, including when no fold is needed.
        Finite density in [0, 1] and positive minLength are required.
        """
        if not isinstance(fp, ExplicitBitVect):
            raise TypeError("FoldToTargetDensity requires ExplicitBitVect")
        if fp.GetNumBits() > 1048576:
            raise ValueError("fold density width exceeds limit 1048576")
        result = _ch.fold_to_target_density(
            fp._to_bytes(), density, minLength, bit_width=fp.GetNumBits()
        )
        return ExplicitBitVect._from_bytes(result["fingerprint"], result["bit_width"])

    # The names of the arguments are RDKit's: ``returnDistance`` gives 1 - similarity.

    @staticmethod
    def TanimotoSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        if isinstance(bv1, SparseIntVect):
            a, b, common = _overlap(bv1, bv2)
            total = a + b - common
            return _result(common / total if total else 0.0, returnDistance)
        _check_widths(bv1, bv2)
        return _result(_tanimoto(_fp_bytes(bv1), _fp_bytes(bv2)), returnDistance)

    @staticmethod
    def DiceSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        if isinstance(bv1, SparseIntVect):
            a, b, common = _overlap(bv1, bv2)
        else:
            a, b, common = _on_counts(bv1, bv2)
        return _result(2.0 * common / (a + b) if a + b else 0.0, returnDistance)

    @staticmethod
    def TverskySimilarity(bv1, bv2, a: float, b: float, returnDistance: bool = False) -> float:
        if isinstance(bv1, SparseIntVect):
            na, nb, common = _overlap(bv1, bv2)
        else:
            na, nb, common = _on_counts(bv1, bv2)
        denominator = a * na + b * nb + (1.0 - a - b) * common
        return _result(common / denominator if denominator else 0.0, returnDistance)

    @staticmethod
    def CosineSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        return _result(common / math.sqrt(a * b) if a and b else 0.0, returnDistance)

    @staticmethod
    def SokalSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        total = 2 * a + 2 * b - 3 * common
        return _result(common / total if total else 0.0, returnDistance)

    @staticmethod
    def RusselSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        _, _, common = _on_counts(bv1, bv2)
        return _result(common / bv1.GetNumBits(), returnDistance)

    @staticmethod
    def KulczynskiSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        value = common * (a + b) / (2.0 * a * b) if a and b else 0.0
        return _result(value, returnDistance)

    @staticmethod
    def McConnaugheySimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        value = (common * (a + b) - a * b) / (a * b) if a and b else 0.0
        return _result(value, returnDistance)

    @staticmethod
    def AsymmetricSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        return _result(common / min(a, b) if min(a, b) else 0.0, returnDistance)

    @staticmethod
    def BraunBlanquetSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        return _result(common / max(a, b) if max(a, b) else 0.0, returnDistance)

    @staticmethod
    def OnBitSimilarity(v1, v2) -> float:
        a, b, common = _on_counts(v1, v2)
        total = a + b - common
        return common / total if total else 0.0

    @staticmethod
    def AllBitSimilarity(v1, v2) -> float:
        a, b, common = _on_counts(v1, v2)
        n = v1.GetNumBits()
        return (n - (a + b - 2 * common)) / n

    @staticmethod
    def RogotGoldbergSimilarity(bv1, bv2, returnDistance: bool = False) -> float:
        a, b, common = _on_counts(bv1, bv2)
        n = bv1.GetNumBits()
        neither = n - a - b + common
        if a + b == 0 or a + b == 2 * n:
            return _result(0.5, returnDistance)
        return _result(common / (a + b) + neither / (2 * n - a - b), returnDistance)

    @staticmethod
    def CreateFromBitString(bits: str) -> ExplicitBitVect:
        vector = ExplicitBitVect(len(bits))
        for i, bit in enumerate(bits):
            if bit == "1":
                vector.SetBit(i)
            elif bit != "0":
                raise ValueError("bit strings hold only 0 and 1")
        return vector

    @staticmethod
    def BitVectToText(bv) -> str:
        return bv.ToBitString()

    @staticmethod
    def BulkTanimotoSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.TanimotoSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkDiceSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.DiceSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkCosineSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.CosineSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkSokalSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.SokalSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkRusselSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.RusselSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkKulczynskiSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.KulczynskiSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkMcConnaugheySimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.McConnaugheySimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkAsymmetricSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.AsymmetricSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkBraunBlanquetSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.BraunBlanquetSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkOnBitSimilarity(v1, v2, returnDistance: bool = False) -> list:
        return [_result(DataStructs.OnBitSimilarity(v1, f), returnDistance) for f in v2]

    @staticmethod
    def BulkAllBitSimilarity(v1, v2, returnDistance: bool = False) -> list:
        return [_result(DataStructs.AllBitSimilarity(v1, f), returnDistance) for f in v2]

    @staticmethod
    def BulkRogotGoldbergSimilarity(bv1, bvList, returnDistance: bool = False) -> list:
        return [DataStructs.RogotGoldbergSimilarity(bv1, f, returnDistance) for f in bvList]

    @staticmethod
    def BulkTverskySimilarity(bv1, bvList, a: float, b: float,
                              returnDistance: bool = False) -> list:
        return [DataStructs.TverskySimilarity(bv1, f, a, b, returnDistance) for f in bvList]

    @staticmethod
    def ConvertToNumpyArray(
        fp: _BitVectorSource, dest: np.ndarray | None = None,
    ) -> np.ndarray:
        """Replace every destination element with the corresponding binary bit.

        Sources provide GetNumBits()/GetOnBits(), including explicit/sparse
        RDKit vectors. A supplied dest must be a plain writable 1D NumPy array
        of exactly that width, with boolean/integer/float dtype and disjoint
        elements. Strided/reversed and non-native byte-order arrays are allowed.
        Only an empty array
        (RDKit's ``np.zeros((0,))`` idiom) is resized. Validation/source errors leave dest unchanged.

        Width and raw on-bit IDs are each limited to 1048576; duplicate IDs are
        idempotent. Invalid shapes/ranges/limits raise ValueError; wrong types
        (including bool widths/IDs) raise TypeError. Source call/iterator errors
        propagate. At most one excess ID is consumed to detect the input cap.
        Arbitrary source callbacks have no timeout.

        Returns the supplied dest, or a new independent int8 array if omitted.
        Optional dest and the returned array are chematic extensions to RDKit's
        in-place-only API. Count fingerprints and whole-RDKit parity are outside
        this binary projection contract.
        """
        from ._numpy_fingerprint import _convert

        # RDKit resizes the destination; only its ``np.zeros((0,))`` idiom is taken.
        if dest is not None and type(dest).__name__ == "ndarray" and dest.shape == (0,):
            dest.resize(int(fp.GetNumBits()), refcheck=False)
        return _convert(fp, dest)


class rdMIF:
    """Checked explicit-charge vacuum and local-solvation interaction fields."""

    Coulomb = _Coulomb
    CoulombDielectric = _CoulombDielectric


# ---------------------------------------------------------------------------
# RDKit's descriptor list, and the modules that define parts of it
# ---------------------------------------------------------------------------

def _descriptor(name: str):
    """A function of one molecule returning RDKit's descriptor ``name``."""
    integer = name in _descriptor_names.INTEGER

    def function(mol: Mol):
        value = mol._descriptors()[name]
        return int(value) if integer else value

    function.__name__ = function.__qualname__ = name
    function.__doc__ = f"RDKit's ``{name}``."
    return function


def _namespace(name: str, members: dict) -> type:
    body = {key: staticmethod(value) for key, value in members.items()}
    body["__doc__"] = f"Mirrors ``rdkit.Chem.{name}``."
    return type(name, (), body)


for _name in _ch.RDKIT_DESCRIPTOR_NAMES:
    if _name not in vars(Descriptors):
        setattr(Descriptors, _name, staticmethod(_descriptor(_name)))

#: RDKit's ``Descriptors.descList``: ``(name, function)`` in RDKit's order.
Descriptors.descList = [
    (name, getattr(Descriptors, name)) for name in _ch.RDKIT_DESCRIPTOR_NAMES
]


def _calc_mol_descriptors(mol: Mol) -> dict:
    """RDKit's ``CalcMolDescriptors``: all 217 values, NaN where RDKit raises."""
    return {name: function(mol) for name, function in Descriptors.descList}


Descriptors.CalcMolDescriptors = staticmethod(_calc_mol_descriptors)


def _forceable(name: str):
    """``_descriptor`` for those RDKit gives ``force`` (recompute its cache)."""
    plain = _descriptor(name)

    def function(mol: Mol, force: bool = False):
        return plain(mol)

    function.__name__ = function.__qualname__ = name
    function.__doc__ = plain.__doc__
    return function


for _name in ("MaxEStateIndex", "MinEStateIndex", "MaxAbsEStateIndex", "MinAbsEStateIndex",
              "MaxPartialCharge", "MinPartialCharge", "MaxAbsPartialCharge",
              "MinAbsPartialCharge"):
    setattr(Descriptors, _name, staticmethod(_forceable(_name)))

Crippen, Lipinski, GraphDescriptors, MolSurf, Fragments = (
    _namespace(module, {name: _descriptor(name) for name in names})
    for module, names in _descriptor_names.MODULES.items()
)
QED = _namespace("QED", {"qed": _descriptor("qed")})

# rdMolDescriptors name -> the descriptor that is the same quantity.
_CALC_NAMES = {
    "CalcBalabanJ": "BalabanJ",
    "CalcChi0n": "Chi0n",
    "CalcChi0v": "Chi0v",
    "CalcChi1n": "Chi1n",
    "CalcChi1v": "Chi1v",
    "CalcChi2n": "Chi2n",
    "CalcChi2v": "Chi2v",
    "CalcChi3n": "Chi3n",
    "CalcChi3v": "Chi3v",
    "CalcChi4n": "Chi4n",
    "CalcChi4v": "Chi4v",
    "CalcHallKierAlpha": "HallKierAlpha",
    "CalcKappa1": "Kappa1",
    "CalcKappa2": "Kappa2",
    "CalcKappa3": "Kappa3",
    "CalcLabuteASA": "LabuteASA",
    "CalcNumAliphaticCarbocycles": "NumAliphaticCarbocycles",
    "CalcNumAliphaticHeterocycles": "NumAliphaticHeterocycles",
    "CalcNumAliphaticRings": "NumAliphaticRings",
    "CalcNumAromaticCarbocycles": "NumAromaticCarbocycles",
    "CalcNumAromaticHeterocycles": "NumAromaticHeterocycles",
    "CalcNumHeterocycles": "NumHeterocycles",
    "CalcNumLipinskiHBA": "NOCount",
    "CalcNumLipinskiHBD": "NHOHCount",
    "CalcNumRadicalElectrons": "NumRadicalElectrons",
    "CalcNumSaturatedCarbocycles": "NumSaturatedCarbocycles",
    "CalcNumSaturatedHeterocycles": "NumSaturatedHeterocycles",
    "CalcNumSaturatedRings": "NumSaturatedRings",
    "CalcNumUnspecifiedAtomStereoCenters": "NumUnspecifiedAtomStereoCenters",
    "CalcNumValenceElectrons": "NumValenceElectrons",
    "CalcPhi": "Phi",
    "CalcSPS": "SPS",
}
for _name, _source in _CALC_NAMES.items():
    _forced = _source.startswith("Chi") and _source[-1] in "nv"
    setattr(rdMolDescriptors, _name,
            staticmethod((_forceable if _forced else _descriptor)(_source)))


def _calc_crippen(mol: Mol) -> tuple:
    """RDKit's ``CalcCrippenDescriptors``: ``(logP, molar refractivity)``."""
    values = mol._descriptors()
    return values["MolLogP"], values["MolMR"]


def _calc_formula(mol: Mol) -> str:
    """RDKit's ``CalcMolFormula``."""
    return mol._mol.formula


rdMolDescriptors.GetMACCSKeysFingerprint = staticmethod(_maccs_keys)
rdMolDescriptors.GetHashedAtomPairFingerprintAsBitVect = staticmethod(_atom_pair_bits)
rdMolDescriptors.GetHashedTopologicalTorsionFingerprintAsBitVect = staticmethod(_torsion_bits)
rdMolDescriptors.CalcCrippenDescriptors = staticmethod(_calc_crippen)
rdMolDescriptors.CalcMolFormula = staticmethod(_calc_formula)
del _name, _source, _forced


# ---------------------------------------------------------------------------
# Import paths: change ``rdkit`` to ``chematic.rdkit_compat`` and keep the rest
# ---------------------------------------------------------------------------

#: ``from chematic.rdkit_compat import Chem`` is this module.
Chem = sys.modules[__name__]
sys.modules[f"{__name__}.Chem"] = Chem
for _name in (
    "AllChem", "Crippen", "Descriptors", "Fragments", "GraphDescriptors", "Lipinski",
    "MACCSkeys", "MolSurf", "QED", "rdFingerprintGenerator", "rdMolDescriptors",
):
    sys.modules[f"{__name__}.{_name}"] = getattr(Chem, _name)
    sys.modules[f"{__name__}.Chem.{_name}"] = getattr(Chem, _name)
sys.modules[f"{__name__}.DataStructs"] = DataStructs

# The modules that are built on the names above.
from . import _compat_modules as _modules  # noqa: E402

inchi = _modules.inchi
MolToInchi = inchi.MolToInchi
MolToInchiKey = inchi.MolToInchiKey
MolFromInchi = inchi.MolFromInchi
rdMolStandardize = _modules.rdMolStandardize
MolStandardize = _modules.MolStandardize
MurckoScaffold = _modules.MurckoScaffold
Scaffolds = _namespace("Scaffolds", {"MurckoScaffold": MurckoScaffold})
BRICS = _modules.BRICS
Recap = _modules.Recap
rdFMCS = _modules.rdFMCS
RDLogger = _modules.RDLogger

for _path, _module in (
    ("inchi", inchi), ("MolStandardize", MolStandardize),
    ("MolStandardize.rdMolStandardize", rdMolStandardize), ("Scaffolds", Scaffolds),
    ("Scaffolds.MurckoScaffold", MurckoScaffold), ("BRICS", BRICS), ("Recap", Recap),
    ("rdFMCS", rdFMCS),
):
    sys.modules[f"{__name__}.{_path}"] = _module
    sys.modules[f"{__name__}.Chem.{_path}"] = _module
sys.modules[f"{__name__}.RDLogger"] = RDLogger

from . import _compat_graph as _graph  # noqa: E402

for _name in _graph.__all__:
    globals()[_name] = getattr(_graph, _name)
__all__ += _graph.__all__

from . import _compat_3d as _3d  # noqa: E402

for _name in _3d.__all__:
    globals()[_name] = getattr(_3d, _name)
__all__ += _3d.__all__
Geometry, ML = _3d.Geometry, _3d.ML
for _name, _module in (("Geometry", Geometry), ("ML", ML), ("ML.Cluster", _3d.Cluster),
                       ("ML.Cluster.Butina", _3d.Butina)):
    sys.modules[f"{__name__}.{_name}"] = _module

rdDistGeom = _namespace("rdDistGeom", {n: getattr(_3d, n) for n in ("EmbedMolecule", "EmbedMultipleConfs")})
rdDistGeom.ETKDGv3 = ETKDGv3
rdForceFieldHelpers = _namespace("rdForceFieldHelpers", {n: getattr(_3d, n) for n in (
    "MMFFHasAllMoleculeParams", "MMFFOptimizeMolecule", "MMFFOptimizeMoleculeConfs",
    "UFFHasAllMoleculeParams", "UFFOptimizeMolecule", "UFFOptimizeMoleculeConfs")})
rdMolAlign = _namespace("rdMolAlign", {n: getattr(_3d, n) for n in _3d.ALIGNMENT})
rdShapeAlign = _namespace("rdShapeAlign", {"AlignMol": _3d._shape_align})
rdDepictor = _namespace("rdDepictor", {"Compute2DCoords": Compute2DCoords})
rdPartialCharges = _namespace("rdPartialCharges", {"ComputeGasteigerCharges": ComputeGasteigerCharges})
for _name, _module in (("rdDistGeom", rdDistGeom), ("rdForceFieldHelpers", rdForceFieldHelpers),
                       ("rdMolAlign", rdMolAlign), ("rdShapeAlign", rdShapeAlign),
                       ("rdDepictor", rdDepictor), ("rdPartialCharges", rdPartialCharges)):
    sys.modules[f"{__name__}.{_name}"] = _module
    sys.modules[f"{__name__}.Chem.{_name}"] = _module
    __all__.append(_name)
for _name in ("EmbedMolecule", "EmbedMultipleConfs", "ETKDGv3", "MMFFHasAllMoleculeParams",
              "MMFFOptimizeMolecule", "MMFFOptimizeMoleculeConfs", "UFFHasAllMoleculeParams",
              "UFFOptimizeMolecule", "UFFOptimizeMoleculeConfs", "Compute2DCoords",
              "ComputeGasteigerCharges"):
    _value = globals()[_name]
    setattr(AllChem, _name, _value if isinstance(_value, type) else staticmethod(_value))
for _name in (*_3d.ALIGNMENT, *_3d.CONFORMER_RMS):
    setattr(AllChem, _name, staticmethod(getattr(_3d, _name)))

#: ``rdkit.Chem.rdchem``, ``rdmolops`` and ``rdmolfiles`` name the same objects.
rdchem = _namespace("rdchem", {})
rdmolops = _namespace("rdmolops", {})
rdmolfiles = _namespace("rdmolfiles", {})
for _module, _names in (
    (rdchem, ("Atom", "Bond", "Mol", "RWMol", "RingInfo", "BondType", "BondStereo",
              "ChiralType", "HybridizationType", "GetPeriodicTable")),
    (rdmolops, ("AddHs", "RemoveHs", "SanitizeMol", "Kekulize", "GetAdjacencyMatrix",
                "GetDistanceMatrix", "RenumberAtoms", "DeleteSubstructs", "ReplaceSubstructs",
                "ReplaceSidechains", "GetMolFrags", "GetFormalCharge", "GetSymmSSSR",
                "RemoveStereochemistry", "PatternFingerprint", "LayeredFingerprint",
                "RDKFingerprint")),
    (rdmolfiles, ("MolFromSmiles", "MolToSmiles", "MolFromSmarts", "MolFromMolBlock",
                  "MolFromMolFile", "MolToMolBlock", "MolFromPDBBlock", "MolFromPDBFile",
                  "MolToPDBBlock", "MolToPDBFile", "MolFromMol2Block", "MolFromMol2File",
                  "MolFragmentToSmiles", "CanonicalRankAtoms", "SDMolSupplier", "SDWriter",
                  "SmilesMolSupplier", "SmilesWriter")),
):
    for _name in _names:
        _value = globals()[_name]
        setattr(_module, _name, _value if isinstance(_value, type) else staticmethod(_value))
for _name, _module in (
    ("rdchem", rdchem), ("rdmolops", rdmolops), ("rdmolfiles", rdmolfiles),
    ("SaltRemover", SaltRemover), ("EnumerateStereoisomers", EnumerateStereoisomers),
):
    sys.modules[f"{__name__}.{_name}"] = _module
    sys.modules[f"{__name__}.Chem.{_name}"] = _module
    __all__.append(_name)

#: As in RDKit, ``AllChem`` also offers the ``Chem`` functions.
for _name in (*__all__, "MolToInchi", "MolToInchiKey", "MolFromInchi",
              "CanonicalRankAtoms", "FindMolChiralCenters"):
    if _name.startswith(("Mol", "Add", "Remove", "Sanitize", "Get", "CanonSmiles", "Renumber",
                         "Kekulize", "Canonical", "FindMol")) and _name not in ("MolSurf", "MolStandardize"):
        _value = globals()[_name]
        setattr(AllChem, _name, _value if isinstance(_value, type) else staticmethod(_value))
AllChem.ReactionFromSmarts = staticmethod(_modules.ReactionFromSmarts)
AllChem.RDKFingerprint = staticmethod(RDKFingerprint)
AllChem.SDMolSupplier = SDMolSupplier

#: ``rdkit.Chem.CHI_*``, the constants of ``ChiralType``.
CHI_UNSPECIFIED = ChiralType.CHI_UNSPECIFIED
CHI_TETRAHEDRAL_CW = ChiralType.CHI_TETRAHEDRAL_CW
CHI_TETRAHEDRAL_CCW = ChiralType.CHI_TETRAHEDRAL_CCW


class rdBase:
    """``rdkit.rdBase`` log switches. chematic writes no log, so they do nothing."""

    class BlockLogs:
        def __enter__(self):
            return self

        def __exit__(self, *exc) -> None:
            return None

    @staticmethod
    def DisableLog(spec: str) -> None:
        return None

    @staticmethod
    def EnableLog(spec: str) -> None:
        return None


# Other module paths under which RDKit offers names that are already here.
rdchem.Conformer = Conformer
rdGeometry = _namespace("rdGeometry", {"Point3D": Point3D})
Geometry.rdGeometry = rdGeometry
cDataStructs = _namespace("cDataStructs", {})
cDataStructs.ExplicitBitVect = ExplicitBitVect
for _name in ("TanimotoSimilarity", "BulkTanimotoSimilarity"):
    setattr(cDataStructs, _name, staticmethod(getattr(DataStructs, _name)))
DataStructs.cDataStructs = cDataStructs
rdChemReactions = _namespace("rdChemReactions", {})
rdChemReactions.ReactionFromSmarts = staticmethod(_modules.ReactionFromSmarts)
Avalon = _namespace("Avalon", {"pyAvalonTools": pyAvalonTools})
for _name, _module in (
    ("Avalon", Avalon), ("Avalon.pyAvalonTools", pyAvalonTools),
    ("rdBase", rdBase), ("rdGeometry", rdGeometry), ("Geometry.rdGeometry", rdGeometry),
    ("DataStructs.cDataStructs", cDataStructs), ("rdChemReactions", rdChemReactions),
    ("Chem.rdGeometry", rdGeometry), ("Chem.rdChemReactions", rdChemReactions),
):
    sys.modules[f"{__name__}.{_name}"] = _module
__all__ += ["CHI_UNSPECIFIED", "CHI_TETRAHEDRAL_CW", "CHI_TETRAHEDRAL_CCW",
            "rdBase", "rdGeometry", "rdChemReactions", "Avalon"]
del _name, _path, _module, _value
