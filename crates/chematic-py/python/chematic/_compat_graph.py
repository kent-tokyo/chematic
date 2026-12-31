"""``rdkit.Chem`` graph functions, the periodic table, PDB and MOL2 reading,
``SaltRemover`` and ``EnumerateStereoisomers``.

Ring lists (``GetSymmSSSR``) hold the same rings as RDKit, not always in the
same order.
"""
from __future__ import annotations

import chematic as _ch

from . import chematic as _native
from ._compat_periodic_data import ELEMENTS as _ELEMENTS
from .rdkit_compat import Mol, MolToSmiles, RWMol


def _from_rdkit_order(native) -> Mol:
    """Wrap a native molecule whose atoms are already in RDKit's order."""
    mol = Mol(native)
    mol._from_smiles = True
    return mol


# -- periodic table ------------------------------------------------------------

_SYMBOLS = {row[0]: z for z, row in enumerate(_ELEMENTS)}


class _PeriodicTable:
    def _row(self, element) -> tuple:
        z = self.GetAtomicNumber(element) if isinstance(element, str) else element
        if not 0 <= z < len(_ELEMENTS):
            raise ValueError(f"atomic number {z} not found")
        return _ELEMENTS[z]

    def GetAtomicNumber(self, symbol: str) -> int:
        try:
            return _SYMBOLS[symbol]
        except KeyError:
            raise ValueError(f"element '{symbol}' not found") from None

    def GetElementSymbol(self, element) -> str:
        return self._row(element)[0]

    def GetElementName(self, element) -> str:
        return self._row(element)[1]

    def GetAtomicWeight(self, element) -> float:
        return self._row(element)[2]

    def GetDefaultValence(self, element) -> int:
        return self._row(element)[3]

    def GetValenceList(self, element) -> tuple:
        return self._row(element)[4]

    def GetNOuterElecs(self, element) -> int:
        return self._row(element)[5]

    def GetRvdw(self, element) -> float:
        return self._row(element)[6]

    def GetRcovalent(self, element) -> float:
        return self._row(element)[7]

    def GetRb0(self, element) -> float:
        return self._row(element)[8]

    def GetMostCommonIsotope(self, element) -> int:
        return self._row(element)[9]

    def GetMostCommonIsotopeMass(self, element) -> float:
        return self._row(element)[10]


_TABLE = _PeriodicTable()


def GetPeriodicTable() -> _PeriodicTable:
    return _TABLE


# -- graph ---------------------------------------------------------------------

def _components(mol: Mol) -> list:
    adjacency = mol._get_adjacency()
    bonds = mol._get_bond_cache()
    seen: set = set()
    found = []
    for start in range(mol.GetNumAtoms()):
        if start in seen:
            continue
        seen.add(start)
        stack, component = [start], []
        while stack:
            atom = stack.pop()
            component.append(atom)
            for b in adjacency[atom]:
                other = bonds[b][0] + bonds[b][1] - atom
                if other not in seen:
                    seen.add(other)
                    stack.append(other)
        found.append(tuple(sorted(component)))
    return found


def GetMolFrags(mol: Mol, asMols: bool = False, sanitizeFrags: bool = True,
                frags: "list | None" = None, fragsMolAtomMapping: "list | None" = None):
    """Connected components, as atom indices or, with ``asMols``, as molecules
    that keep the input's atom order and stereo."""
    if sanitizeFrags is not True:
        raise NotImplementedError("only sanitizeFrags=True is supported")
    components = _components(mol)
    if frags is not None:
        owner = [0] * mol.GetNumAtoms()
        for number, component in enumerate(components):
            for atom in component:
                owner[atom] = number
        frags[:] = owner
    if fragsMolAtomMapping is not None:
        fragsMolAtomMapping[:] = components
    if not asMols:
        return tuple(components)
    if len(components) == 1:
        return (_from_rdkit_order(mol._mol),)
    parts = []
    for component in components:
        editable = RWMol(mol)
        for atom in reversed(range(mol.GetNumAtoms())):
            if atom not in component:
                editable.RemoveAtom(atom)
        part = editable.GetMol()
        part._from_smiles = mol._from_smiles
        parts.append(part)
    return tuple(parts)


def GetFormalCharge(mol: Mol) -> int:
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def GetSymmSSSR(mol: Mol) -> tuple:
    return tuple(tuple(ring) for ring in mol._mol._rdkit_ring_atoms())


def CanonicalRankAtoms(mol: Mol, breakTies: bool = True, includeChirality: bool = True,
                       includeIsotopes: bool = True) -> tuple:
    return tuple(mol._mol.rdkit_canonical_rank_atoms(
        break_ties=breakTies, include_chirality=includeChirality,
        include_isotopes=includeIsotopes))


def FindMolChiralCenters(mol: Mol, force: bool = True, includeUnassigned: bool = False,
                         includeCIP: bool = True, useLegacyImplementation: bool = True) -> list:
    """RDKit's default (legacy) perception only."""
    if not (force and includeCIP and useLegacyImplementation):
        raise NotImplementedError("only force, includeCIP and useLegacyImplementation=True")
    return mol._mol.rdkit_chiral_centers(includeUnassigned)


def RemoveStereochemistry(mol: Mol) -> None:
    """Remove all stereo information from ``mol`` in place."""
    mol._replace(mol._mol.remove_stereo())


def MolFragmentToSmiles(mol: Mol, atomsToUse, bondsToUse=None, atomSymbols=None,
                        bondSymbols=None, isomericSmiles: bool = True,
                        kekuleSmiles: bool = False, rootedAtAtom: int = -1,
                        canonical: bool = True, allBondsExplicit: bool = False,
                        allHsExplicit: bool = False) -> str:
    if atomSymbols is not None or bondSymbols is not None:
        raise NotImplementedError("atomSymbols and bondSymbols are not supported")
    return mol._mol.rdkit_fragment_smiles(
        list(atomsToUse), None if bondsToUse is None else list(bondsToUse),
        isomeric=isomericSmiles, kekule=kekuleSmiles, canonical=canonical,
        all_bonds_explicit=allBondsExplicit, all_hs_explicit=allHsExplicit,
        rooted_at_atom=None if rootedAtAtom < 0 else rootedAtAtom)


# -- PDB and MOL2 ---------------------------------------------------------------

def _with_coords(found) -> "Mol | None":
    if found is None:
        return None
    native, coords = found
    from ._compat_3d import Conformer

    mol = _from_rdkit_order(native)
    mol.AddConformer(Conformer._from(coords), assignId=True)
    return mol


def MolFromPDBBlock(molBlock: str, sanitize: bool = True, removeHs: bool = True,
                    flavor: int = 0, proximityBonding: bool = True) -> "Mol | None":
    return _with_coords(_native.rdkit_from_pdb_block(
        molBlock, sanitize, removeHs, proximityBonding, flavor))


def MolFromPDBFile(molFileName: str, sanitize: bool = True, removeHs: bool = True,
                   flavor: int = 0, proximityBonding: bool = True) -> "Mol | None":
    with open(molFileName, encoding="utf-8", errors="replace") as handle:
        return MolFromPDBBlock(handle.read(), sanitize, removeHs, flavor, proximityBonding)


def MolToPDBBlock(mol: Mol, confId: int = -1, flavor: int = 0) -> str:
    if confId != -1 or flavor != 0:
        raise NotImplementedError("only confId=-1 and flavor=0 are supported")
    coords = mol.GetConformer()._xyz if mol._conformers else None
    return mol._mol.rdkit_pdb_block(coords)


def MolToPDBFile(mol: Mol, filename: str, confId: int = -1, flavor: int = 0) -> None:
    block = MolToPDBBlock(mol, confId, flavor)
    with open(filename, "w", encoding="utf-8") as handle:
        handle.write(block)


def MolFromMol2Block(molBlock: str, sanitize: bool = True, removeHs: bool = True,
                     cleanupSubstructures: bool = True) -> "Mol | None":
    return _with_coords(_native.rdkit_from_mol2_block(
        molBlock, sanitize, removeHs, cleanupSubstructures))


def MolFromMol2File(molFileName: str, sanitize: bool = True, removeHs: bool = True,
                    cleanupSubstructures: bool = True) -> "Mol | None":
    with open(molFileName, encoding="utf-8", errors="replace") as handle:
        return MolFromMol2Block(handle.read(), sanitize, removeHs, cleanupSubstructures)


# -- salts and stereoisomers -----------------------------------------------------

class SaltRemover:
    """``rdkit.Chem.SaltRemover``."""

    class SaltRemover:
        def __init__(self, defnFilename=None, defnData: "str | None" = None,
                     defnFormat=None, useChirality: bool = False) -> None:
            if defnFilename is not None:
                with open(defnFilename, encoding="utf-8") as handle:
                    defnData = handle.read()
            self._remover = _ch.SaltRemover(defnData, use_chirality=useChirality)

        def StripMol(self, mol: Mol, dontRemoveEverything: bool = False,
                     sanitize: bool = True) -> Mol:
            if sanitize is not True:
                raise NotImplementedError("only sanitize=True is supported")
            result = self._remover.strip_mol(mol._mol, dontRemoveEverything)
            return _from_rdkit_order(result)


class StereoEnumerationOptions:
    """Only the default ``onlyUnassigned=True, unique=True`` without embedding."""

    def __init__(self, tryEmbedding: bool = False, onlyUnassigned: bool = True,
                 maxIsomers: int = 1024, rand=None, unique: bool = True,
                 onlyStereoGroups: bool = False) -> None:
        if tryEmbedding or rand is not None or onlyStereoGroups:
            raise NotImplementedError("tryEmbedding, rand and onlyStereoGroups are not supported")
        self.onlyUnassigned = onlyUnassigned
        self.unique = unique
        self.maxIsomers = maxIsomers


class EnumerateStereoisomers:
    """``rdkit.Chem.EnumerateStereoisomers``. The isomers come sorted by their
    SMILES, in SMILES atom order."""

    StereoEnumerationOptions = StereoEnumerationOptions

    @staticmethod
    def EnumerateStereoisomers(mol: Mol, options: "StereoEnumerationOptions | None" = None):
        options = options or StereoEnumerationOptions()
        for isomer in mol._mol.rdkit_stereoisomers(
                options.onlyUnassigned, options.unique, options.maxIsomers):
            yield _from_rdkit_order(isomer)


__all__ = [
    "CanonicalRankAtoms", "FindMolChiralCenters", "GetFormalCharge", "GetMolFrags",
    "GetPeriodicTable", "GetSymmSSSR", "MolFragmentToSmiles", "MolFromMol2Block",
    "MolFromMol2File", "MolFromPDBBlock", "MolFromPDBFile", "MolToPDBBlock",
    "MolToPDBFile", "RemoveStereochemistry", "SaltRemover", "EnumerateStereoisomers",
]
