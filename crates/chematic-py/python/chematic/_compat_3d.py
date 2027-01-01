"""Conformers, ETKDG embedding, MMFF and UFF optimization, alignment, 2D
coordinates, Gasteiger charges and Butina clustering, under RDKit's names.

Embedding, MMFF and UFF need explicit hydrogens (``Chem.AddHs``). Only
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


def UFFHasAllMoleculeParams(mol: Mol) -> bool:
    return mol._mol.rdkit_uff_has_all_params()


def _uff(mol: Mol, conf: Conformer, maxIters: int, thresh: float, ignore: bool):
    _explicit(mol, "UFF")
    if not UFFHasAllMoleculeParams(mol):
        # RDKit leaves the terms of these atoms out and reports success.
        raise NotImplementedError("UFF has no parameters for an atom of this molecule")
    status, energy, coords = mol._mol.rdkit_uff_optimize(conf._xyz, maxIters, thresh, ignore)
    conf._xyz = [list(p) for p in coords]
    return status, energy


def UFFOptimizeMolecule(mol: Mol, maxIters: int = 200, vdwThresh: float = 10.0,
                        confId: int = -1, ignoreInterfragInteractions: bool = True) -> int:
    """0 converged, 1 more iterations needed."""
    return _uff(mol, mol.GetConformer(confId), maxIters, vdwThresh,
                ignoreInterfragInteractions)[0]


def UFFOptimizeMoleculeConfs(mol: Mol, numThreads: int = 1, maxIters: int = 200,
                             vdwThresh: float = 10.0,
                             ignoreInterfragInteractions: bool = True) -> list:
    return [_uff(mol, c, maxIters, vdwThresh, ignoreInterfragInteractions)
            for c in mol.GetConformers()]


def _matched(call, *args, **options):
    """Run an alignment; like RDKit, raise RuntimeError when no atoms match."""
    try:
        return call(*args, **options)
    except ValueError as error:
        if "No sub-structure match" in str(error):
            raise RuntimeError(str(error)) from None
        raise


def _pairs(atomMap) -> "list | None":
    return [(int(p), int(r)) for p, r in atomMap] if atomMap else None


def _list(weights) -> "list | None":
    return None if weights is None or len(weights) == 0 else [float(w) for w in weights]


def _move(conf: Conformer, transform) -> None:
    conf._xyz = [[r[0] * x + r[1] * y + r[2] * z + r[3] for r in transform[:3]]
                 for x, y, z in conf._xyz]


def _align(prbMol, refMol, prb, ref, atomMap, weights, reflect, maxIters):
    return _matched(prbMol._mol.rdkit_align, prb._xyz, ref._xyz, _pairs(atomMap), _list(weights),
                    bool(reflect), maxIters, refMol._mol)


def GetAlignmentTransform(prbMol: Mol, refMol: Mol, prbCid: int = -1, refCid: int = -1,
                          atomMap=(), weights=(), reflect: bool = False,
                          maxIters: int = 50) -> tuple:
    """``(RMSD, 4x4 numpy array)``; nothing is moved."""
    import numpy

    rms, transform = _align(prbMol, refMol, prbMol.GetConformer(prbCid),
                            refMol.GetConformer(refCid), atomMap, weights, reflect, maxIters)
    return rms, numpy.array(transform)


def AlignMol(prbMol: Mol, refMol: Mol, prbCid: int = -1, refCid: int = -1,
             atomMap=(), weights=(), reflect: bool = False, maxIters: int = 50) -> float:
    """Move the probe's conformer onto the reference and return the RMSD.

    ``atomMap`` lists ``(probe atom, reference atom)`` pairs; without it the
    first match of the probe in the reference is used."""
    conf = prbMol.GetConformer(prbCid)
    rms, transform = _align(prbMol, refMol, conf, refMol.GetConformer(refCid),
                            atomMap, weights, reflect, maxIters)
    _move(conf, transform)
    return rms


def AlignMolConformers(mol: Mol, atomIds=(), confIds=(), weights=(), reflect: bool = False,
                       maxIters: int = 50, RMSlist: "list | None" = None) -> None:
    """Move the conformers onto the first one; ``RMSlist`` receives the RMSDs."""
    confs = [mol.GetConformer(int(i)) for i in confIds] if confIds else list(mol.GetConformers())
    pairs = [(int(i), int(i)) for i in (atomIds or range(mol.GetNumAtoms()))]
    for conf in confs[1:]:
        rms, transform = _align(mol, mol, conf, confs[0], pairs, weights, reflect, maxIters)
        _move(conf, transform)
        if RMSlist is not None:
            RMSlist.append(rms)


def _best(prbMol, refMol, prb, ref, maps, maxMatches, symmetrize, weights):
    """``(RMSD, transform, atom map)`` over all matches, or over ``maps``."""
    if not maps:
        return _matched(prbMol._mol.rdkit_best_alignment, prb._xyz, ref._xyz, maxMatches,
                        symmetrize, _list(weights), refMol._mol)
    fits = ((*_align(prbMol, refMol, prb, ref, m, weights, False, 50), _pairs(m)) for m in maps)
    return min(fits, key=lambda fit: fit[0])


def GetBestAlignmentTransform(prbMol: Mol, refMol: Mol, prbCid: int = -1, refCid: int = -1,
                              map=(), maxMatches: int = 1000000,
                              symmetrizeConjugatedTerminalGroups: bool = True, weights=(),
                              reflect: bool = False, maxIters: int = 50,
                              numThreads: int = 1) -> tuple:
    """``(RMSD, 4x4 numpy array, atom map)``; nothing is moved."""
    import numpy

    if reflect or maxIters != 50:
        raise NotImplementedError("only reflect=False and maxIters=50 are supported")
    rms, transform, pairs = _best(
        prbMol, refMol, prbMol.GetConformer(prbCid), refMol.GetConformer(refCid), map,
        maxMatches, symmetrizeConjugatedTerminalGroups, weights)
    return rms, numpy.array(transform), tuple(tuple(p) for p in pairs)


def GetBestRMS(prbMol: Mol, refMol: Mol, prbId: int = -1, refId: int = -1, map=None,
               maxMatches: int = 1000000, symmetrizeConjugatedTerminalGroups: bool = True,
               weights=(), numThreads: int = 1) -> float:
    """The smallest RMSD over symmetric matches; the probe is left aligned."""
    conf = prbMol.GetConformer(prbId)
    rms, transform, _ = _best(prbMol, refMol, conf, refMol.GetConformer(refId), map, maxMatches,
                              symmetrizeConjugatedTerminalGroups, weights)
    _move(conf, transform)
    return rms


def CalcRMS(prbMol: Mol, refMol: Mol, prbId: int = -1, refId: int = -1, map=None,
            maxMatches: int = 1000000, symmetrizeConjugatedTerminalGroups: bool = True,
            weights=()) -> float:
    """The smallest RMSD over symmetric matches, without moving the probe."""
    if map:
        raise NotImplementedError("map is not supported")
    return _matched(prbMol._mol.rdkit_calc_rms, prbMol.GetConformer(prbId)._xyz,
                    refMol.GetConformer(refId)._xyz, maxMatches,
                    symmetrizeConjugatedTerminalGroups, _list(weights), refMol._mol)


def GetAllConformerBestRMS(mol: Mol, numThreads: int = 1, map=None, maxMatches: int = 1000000,
                           symmetrizeConjugatedTerminalGroups: bool = True, weights=()) -> tuple:
    """Best RMSDs in ``(1,0), (2,0), (2,1), ...`` order; nothing is moved."""
    if map:
        raise NotImplementedError("map is not supported")
    return tuple(mol._mol.rdkit_all_conformer_best_rms(
        [c._xyz for c in mol.GetConformers()], maxMatches,
        symmetrizeConjugatedTerminalGroups, _list(weights)))


def GetConformerRMS(mol: Mol, confId1: int, confId2: int, atomIds=None,
                    prealigned: bool = False) -> float:
    """RMSD over all atoms; aligns the second conformer unless ``prealigned``."""
    if not prealigned:
        AlignMolConformers(mol, confIds=[confId1, confId2], atomIds=atomIds)
    a, b = mol.GetConformer(confId1)._xyz, mol.GetConformer(confId2)._xyz
    return (sum((u - v) ** 2 for p, q in zip(a, b) for u, v in zip(p, q)) / len(a)) ** 0.5


def GetConformerRMSMatrix(mol: Mol, atomIds=None, prealigned: bool = False) -> list:
    """The lower triangle of RMSDs, after aligning to the first conformer."""
    ids = [c.GetId() for c in mol.GetConformers()]
    first: list = []
    if prealigned:
        first = [GetConformerRMS(mol, ids[0], i, prealigned=True) for i in ids[1:]]
    else:
        AlignMolConformers(mol, atomIds=atomIds, RMSlist=first)
    out = []
    for i in range(1, len(ids)):
        out.append(first[i - 1])
        out += [GetConformerRMS(mol, ids[i], ids[j], prealigned=True) for j in range(1, i)]
    return out


def _shape_align(ref: Mol, probe: Mol, refConfId: int = -1, probeConfId: int = -1,
                 useColors: bool = True, opt_param: float = 1.0, max_preiters: int = 10,
                 max_postiters: int = 30) -> tuple:
    """``rdShapeAlign.AlignMol``: move the probe to the best shape overlap and
    return ``(shape Tanimoto, colour Tanimoto)``."""
    conf = probe.GetConformer(probeConfId)
    shape, color, coords = _native.rdkit_shape_align(
        ref._mol, ref.GetConformer(refConfId)._xyz, probe._mol, conf._xyz, use_colors=useColors,
        opt_param=opt_param, max_preiters=max_preiters, max_postiters=max_postiters)
    conf._xyz = [list(p) for p in coords]
    return shape, color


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
    "UFFHasAllMoleculeParams", "UFFOptimizeMolecule", "UFFOptimizeMoleculeConfs",
    "Compute2DCoords", "ComputeGasteigerCharges",
]

#: ``rdkit.Chem.rdMolAlign``, also in ``AllChem``.
ALIGNMENT = (
    "AlignMol", "AlignMolConformers", "GetAlignmentTransform", "GetBestAlignmentTransform",
    "GetBestRMS", "CalcRMS", "GetAllConformerBestRMS",
)
#: Only in ``AllChem``.
CONFORMER_RMS = ("GetConformerRMS", "GetConformerRMSMatrix")
