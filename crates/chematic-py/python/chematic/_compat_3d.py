"""Conformers, ETKDG embedding, MMFF optimization, 2D coordinates, Gasteiger
charges and Butina clustering, under RDKit's names.

Embedding and MMFF need explicit hydrogens (``Chem.AddHs``). Only
``ETKDGv3()`` or ``randomSeed`` select the embedding.
"""
from __future__ import annotations

import random

from . import chematic as _native
from .rdkit_compat import Mol


class Point3D:
    __slots__ = ("x", "y", "z")

    def __init__(self, x: float = 0.0, y: float = 0.0, z: float = 0.0) -> None:
        self.x, self.y, self.z = float(x), float(y), float(z)

    def __getitem__(self, i: int) -> float:
        return (self.x, self.y, self.z)[i]

    def __len__(self) -> int:
        return 3

    def Distance(self, other: "Point3D") -> float:
        return sum((a - b) ** 2 for a, b in zip(self, other)) ** 0.5

    def __repr__(self) -> str:
        return f"Point3D({self.x}, {self.y}, {self.z})"


class Geometry:
    """``rdkit.Geometry``."""

    Point3D = Point3D


class Conformer:
    def __init__(self, numAtoms: int = 0) -> None:
        self._xyz = [[0.0, 0.0, 0.0] for _ in range(numAtoms)]
        self._id = 0
        self._is3d = True

    @classmethod
    def _from(cls, coords, is3d: bool = True) -> "Conformer":
        conf = cls()
        conf._xyz = [[float(v) for v in (list(p) + [0.0])[:3]] for p in coords]
        conf._is3d = is3d
        return conf

    def GetPositions(self):
        """An ``(atoms, 3)`` numpy array, a copy as in RDKit."""
        import numpy

        return numpy.array(self._xyz, dtype=float).reshape(len(self._xyz), 3)

    def GetAtomPosition(self, i: int) -> Point3D:
        return Point3D(*self._xyz[i])

    def SetAtomPosition(self, i: int, position) -> None:
        if i >= len(self._xyz):
            self._xyz += [[0.0, 0.0, 0.0] for _ in range(i + 1 - len(self._xyz))]
        self._xyz[i] = [float(position[0]), float(position[1]), float(position[2])]

    def GetNumAtoms(self) -> int:
        return len(self._xyz)

    def GetId(self) -> int:
        return self._id

    def SetId(self, i: int) -> None:
        self._id = i

    def Is3D(self) -> bool:
        return self._is3d

    def Set3D(self, value: bool) -> None:
        self._is3d = bool(value)


def _explicit(mol: Mol, what: str) -> None:
    if any(a[4] for a in mol._get_atom_cache()):
        raise NotImplementedError(f"{what} needs explicit hydrogens: call Chem.AddHs first")


class ETKDGv3:
    """The parameters that are supported: the seed."""

    __slots__ = ("randomSeed",)

    def __init__(self) -> None:
        self.randomSeed = -1


def _seed(params, randomSeed: int) -> int:
    seed = params.randomSeed if params is not None else randomSeed
    return random.randrange(1, 2**31 - 1) if seed == -1 else seed


def EmbedMolecule(mol: Mol, params: "ETKDGv3 | None" = None, *,
                  randomSeed: int = -1, clearConfs: bool = True) -> int:
    """0 on success (the conformer's id), -1 if embedding fails."""
    _explicit(mol, "EmbedMolecule")
    try:
        coords = mol._mol.rdkit_embed(random_seed=_seed(params, randomSeed))
    except RuntimeError:
        return -1
    if clearConfs:
        mol._conformers.clear()
    return mol.AddConformer(Conformer._from(coords), assignId=True)


def EmbedMultipleConfs(mol: Mol, numConfs: int = 10, params: "ETKDGv3 | None" = None, *,
                       randomSeed: int = -1, pruneRmsThresh: float = -1.0,
                       clearConfs: bool = True) -> list:
    _explicit(mol, "EmbedMultipleConfs")
    found = mol._mol.rdkit_embed_multiple_confs(
        numConfs, random_seed=_seed(params, randomSeed), prune_rms_thresh=pruneRmsThresh)
    if clearConfs:
        mol._conformers.clear()
    return [mol.AddConformer(Conformer._from(c), assignId=True) for c in found]


def MMFFHasAllMoleculeParams(mol: Mol) -> bool:
    _explicit(mol, "MMFF")
    zeros = [[0.0, 0.0, 0.0]] * mol.GetNumAtoms()
    try:
        mol._mol.rdkit_mmff_energy(zeros)
    except ValueError:
        return False
    return True


def _mmff(mol: Mol, conf: Conformer, variant: str, maxIters: int, thresh: float, ignore: bool):
    if not MMFFHasAllMoleculeParams(mol):
        return -1, -1.0
    status, energy, coords = mol._mol.rdkit_mmff_optimize(
        conf._xyz, maxIters, variant, thresh, ignore)
    conf._xyz = [list(p) for p in coords]
    return status, energy


def MMFFOptimizeMolecule(mol: Mol, mmffVariant: str = "MMFF94", maxIters: int = 200,
                         nonBondedThresh: float = 100.0, confId: int = -1,
                         ignoreInterfragInteractions: bool = True) -> int:
    """0 converged, 1 more iterations needed, -1 no parameters."""
    return _mmff(mol, mol.GetConformer(confId), mmffVariant, maxIters, nonBondedThresh,
                 ignoreInterfragInteractions)[0]


def MMFFOptimizeMoleculeConfs(mol: Mol, numThreads: int = 1, maxIters: int = 200,
                              mmffVariant: str = "MMFF94", nonBondedThresh: float = 100.0,
                              ignoreInterfragInteractions: bool = True) -> list:
    return [_mmff(mol, c, mmffVariant, maxIters, nonBondedThresh, ignoreInterfragInteractions)
            for c in mol.GetConformers()]


def Compute2DCoords(mol: Mol, canonOrient: bool = True, clearConfs: bool = True) -> int:
    """RDKit's default 2D depiction, for a molecule read from SMILES."""
    if canonOrient is not True or not mol._from_smiles:
        raise NotImplementedError("only the default orientation of a molecule read from SMILES")
    coords = mol._mol.rdkit_2d_coords()
    if len(coords) != mol.GetNumAtoms():
        raise NotImplementedError("the molecule has atoms that SMILES reading removes")
    if clearConfs:
        mol._conformers.clear()
    return mol.AddConformer(Conformer._from(coords, is3d=False), assignId=True)


def ComputeGasteigerCharges(mol: Mol, nIter: int = 12, throwOnParamFailure: bool = False) -> None:
    if nIter != 12 or throwOnParamFailure:
        raise NotImplementedError("only nIter=12 and throwOnParamFailure=False are supported")
    native = mol._mol.rdkit_parsed() if mol._from_smiles else mol._mol
    charges = native.gasteiger_charges()
    if len(charges) != mol.GetNumAtoms():
        raise NotImplementedError("the molecule has atoms that SMILES reading removes")
    for atom, charge in zip(mol.GetAtoms(), charges):
        atom.SetDoubleProp("_GasteigerCharge", charge)


class Butina:
    """``rdkit.ML.Cluster.Butina``, for a precomputed lower-triangle distance list."""

    @staticmethod
    def ClusterData(data, nPts: int, distThresh: float, isDistData: bool = False,
                    distFunc=None, reordering: bool = False) -> tuple:
        if not isDistData or distFunc is not None or reordering:
            raise NotImplementedError("only isDistData=True without reordering is supported")
        return tuple(tuple(c) for c in _native.butina_cluster_distances(list(data), nPts, distThresh))


class Cluster:
    Butina = Butina


class ML:
    Cluster = Cluster


__all__ = [
    "Point3D", "Conformer", "ETKDGv3", "EmbedMolecule", "EmbedMultipleConfs",
    "MMFFHasAllMoleculeParams", "MMFFOptimizeMolecule", "MMFFOptimizeMoleculeConfs",
    "Compute2DCoords", "ComputeGasteigerCharges",
]
