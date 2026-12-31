"""RDKit modules backed by chematic: InChI, Murcko scaffolds, standardization,
BRICS, RECAP, FMCS, reactions and RDLogger.

Only the options whose results match RDKit are accepted; anything else raises
``NotImplementedError``. Molecules returned by :mod:`MurckoScaffold` and
``TautomerEnumerator`` are read from canonical SMILES, so their atom order is
not the input's. A molecule that a standardization step changes can list its
atoms in another order than RDKit, and ``RunReactants`` can list the same
product sets in another order.
"""
from __future__ import annotations

import re

import chematic as _ch

from .rdkit_compat import Mol, MolFromSmiles, MolToSmiles, RWMol, _SmartsQuery


def _refuse(name: str, value, default) -> None:
    if value != default:
        raise NotImplementedError(f"{name}={value!r} is not supported; only {default!r}")


def _refuse_any(args, kwargs) -> None:
    if args or kwargs:
        raise NotImplementedError("extra options are not supported")


def _native(mol: Mol):
    if not isinstance(mol, Mol):
        raise TypeError("expected a Mol")
    return mol._mol


_TRANSITION_METALS = frozenset((*range(21, 31), *range(39, 49), *range(57, 81)))


def _no_complex(mol: Mol) -> None:
    """RDKit splits metal complexes into other charges than chematic does."""
    if any(a.GetAtomicNum() in _TRANSITION_METALS and a.GetDegree() for a in mol.GetAtoms()):
        raise NotImplementedError("bonded transition metals are not supported here")


def _wrap(native) -> Mol:
    wrapped = Mol(native.apply_aromaticity("rdkit_like"))
    wrapped._from_smiles = True
    return wrapped


def _from_smiles(smiles: str) -> Mol:
    if not smiles:  # no scaffold: RDKit returns an empty molecule
        return RWMol().GetMol()
    mol = MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not read the result SMILES {smiles!r}")
    return mol


# -- InChI -------------------------------------------------------------------

class inchi:
    """``rdkit.Chem.inchi``."""

    @staticmethod
    def MolToInchi(mol: Mol, *args, **kwargs) -> str:
        _refuse_any(args, kwargs)
        return _native(mol).standard_inchi_rdkit_smiles_model

    @staticmethod
    def MolToInchiKey(mol: Mol, *args, **kwargs) -> str:
        _refuse_any(args, kwargs)
        return _native(mol).standard_inchikey_rdkit_smiles_model

    @staticmethod
    def MolFromInchi(inchi: str, sanitize: bool = True, removeHs: bool = True,
                     *args, **kwargs) -> "Mol | None":
        _refuse("sanitize", sanitize, True)
        _refuse("removeHs", removeHs, True)
        _refuse_any(args, kwargs)
        try:
            return _wrap(_ch.from_inchi(inchi))
        except ValueError:
            return None


# -- Murcko scaffolds ---------------------------------------------------------

class MurckoScaffold:
    """``rdkit.Chem.Scaffolds.MurckoScaffold``."""

    @staticmethod
    def GetScaffoldForMol(mol: Mol) -> Mol:
        return _from_smiles(_native(mol).rdkit_murcko_scaffold())

    @staticmethod
    def MurckoScaffoldSmiles(smiles: "str | None" = None, mol: "Mol | None" = None,
                             includeChirality: bool = False) -> str:
        if smiles:
            mol = _from_smiles(smiles)
        if mol is None:
            raise ValueError("No molecule provided")
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        if includeChirality:
            return scaffold._mol.rdkit_smiles
        return MolToSmiles(scaffold, isomericSmiles=False)


# -- standardization ----------------------------------------------------------

def _standardizer(method: str):
    def run(mol: Mol) -> Mol:
        native = _native(mol)
        _no_complex(mol)
        changed = getattr(native, method)()
        if changed.rdkit_smiles == native.rdkit_smiles:
            return _wrap(native)  # keeps the input's atom order, as RDKit does
        return _wrap(changed)
    return run


class _Plain:
    def __init__(self, *args, **kwargs) -> None:
        _refuse_any(args, kwargs)


class LargestFragmentChooser(_Plain):
    choose = staticmethod(_standardizer("rdkit_largest_fragment"))


class Uncharger(_Plain):
    uncharge = staticmethod(_standardizer("rdkit_uncharge"))


class Normalizer(_Plain):
    normalize = staticmethod(_standardizer("normalize_groups"))


class Reionizer(_Plain):
    reionize = staticmethod(_standardizer("reionize"))


def _canonical_tautomer(mol: Mol) -> Mol:
    return _from_smiles(_native(mol).rdkit_canonical_tautomer())


class TautomerEnumerator(_Plain):
    Canonicalize = staticmethod(_canonical_tautomer)


def _parent(method: str):
    plain = _standardizer(method)

    def run(mol: Mol, *args, **kwargs) -> Mol:
        _refuse_any(args, kwargs)
        return plain(mol)
    return run


def _cleanup(mol: Mol, *args, **kwargs) -> Mol:
    _refuse_any(args, kwargs)
    return _standardizer("cleanup")(mol)


def _standardize_smiles(smiles: str) -> str:
    return _cleanup(_from_smiles(smiles))._mol.rdkit_smiles


class rdMolStandardize:
    """``rdkit.Chem.MolStandardize.rdMolStandardize``."""

    Cleanup = staticmethod(_cleanup)
    StandardizeSmiles = staticmethod(_standardize_smiles)
    FragmentParent = staticmethod(_parent("rdkit_fragment_parent"))
    ChargeParent = staticmethod(_parent("rdkit_charge_parent"))
    CanonicalTautomer = staticmethod(_canonical_tautomer)
    LargestFragmentChooser = LargestFragmentChooser
    Uncharger = Uncharger
    Normalizer = Normalizer
    Reionizer = Reionizer
    TautomerEnumerator = TautomerEnumerator


class MolStandardize:
    rdMolStandardize = rdMolStandardize


# -- BRICS and RECAP ------------------------------------------------------------

class BRICS:
    """``rdkit.Chem.BRICS``."""

    @staticmethod
    def BRICSDecompose(mol: Mol, allNodes=None, minFragmentSize: int = 1, onlyUseReactions=None,
                       silent: bool = True, keepNonLeafNodes: bool = False,
                       singlePass: bool = False, returnMols: bool = False):
        _refuse("allNodes", allNodes, None)
        found = _ch.brics_decompose(
            _native(mol), min_fragment_size=minFragmentSize, keep_non_leaf_nodes=keepNonLeafNodes,
            single_pass=singlePass, only_use_reactions=onlyUseReactions)
        if returnMols:
            return [_from_smiles(s) for s in found]
        return set(found)

    @staticmethod
    def FindBRICSBonds(mol: Mol, randomizeOrder: bool = False, silent: bool = True):
        _refuse("randomizeOrder", randomizeOrder, False)
        return iter(_ch.find_brics_bonds(_native(mol)))

    @staticmethod
    def BreakBRICSBonds(mol: Mol, bonds=None, sanitize: bool = True, silent: bool = True) -> Mol:
        _refuse("sanitize", sanitize, True)
        return _wrap(_ch.break_brics_bonds(_native(mol), bonds=None if bonds is None else list(bonds)))


class Recap:
    """``rdkit.Chem.Recap``."""

    @staticmethod
    def RecapDecompose(mol: Mol, allNodes=None, minFragmentSize: int = 0, onlyUseReactions=None):
        _refuse("allNodes", allNodes, None)
        return _ch.recap_decompose(
            _native(mol), min_fragment_size=minFragmentSize, only_use_reactions=onlyUseReactions)


# -- maximum common substructure ----------------------------------------------

_ATOM_COMPARE = {0: "any", 1: "elements", 2: "isotopes"}
_BOND_COMPARE = {0: "any", 1: "order", 2: "orderexact"}
_RING_COMPARE = {0: "ignore", 1: "permissive", 2: "strict"}


class MCSResult:
    """Result of :meth:`rdFMCS.FindMCS`.

    ``smartsString`` is chematic's spelling of the query: it has the same size
    as RDKit's but lists the atoms in another order.
    """

    def __init__(self, smarts: str, canceled: bool) -> None:
        self.smartsString = smarts
        self.canceled = canceled
        self.queryMol: "_SmartsQuery | None" = None
        self.numAtoms = self.numBonds = 0
        if smarts:
            self.queryMol = _SmartsQuery(smarts)
            self.numAtoms = _ch.compile_smarts(smarts).atom_count
            # A connected pattern: a spanning tree plus one bond per ring closure.
            closures = re.findall(r"%\d\d|\d", re.sub(r"\[[^\]]*\]", "", smarts))
            self.numBonds = self.numAtoms - 1 + len(closures) // 2


class rdFMCS:
    """``rdkit.Chem.rdFMCS``."""

    class AtomCompare:
        CompareAny, CompareElements, CompareIsotopes = 0, 1, 2

    class BondCompare:
        CompareAny, CompareOrder, CompareOrderExact = 0, 1, 2

    class RingCompare:
        IgnoreRingFusion, PermissiveRingFusion, StrictRingFusion = 0, 1, 2

    @staticmethod
    def FindMCS(mols, maximizeBonds: bool = True, threshold: float = 1.0, timeout: int = 3600,
                verbose: bool = False, matchValences: bool = False,
                ringMatchesRingOnly: bool = False, completeRingsOnly: bool = False,
                matchChiralTag: bool = False, seedSmarts: str = "", atomCompare: int = 1,
                bondCompare: int = 1, ringCompare: int = 0) -> MCSResult:
        _refuse("maximizeBonds", maximizeBonds, True)
        _refuse("verbose", verbose, False)
        _refuse("matchChiralTag", matchChiralTag, False)
        _refuse("atomCompare", atomCompare, 1)
        _refuse("bondCompare", bondCompare, 1)
        smarts, canceled = _ch.find_mcs_smarts_checked(
            [_native(m) for m in mols], threshold=threshold, timeout_ms=int(timeout * 1000), match_valences=matchValences,
            ring_matches_ring_only=ringMatchesRingOnly, complete_rings_only=completeRingsOnly,
            seed_smarts=seedSmarts or None, ring_compare=_RING_COMPARE[int(ringCompare)],
            rdkit_view=True)
        if completeRingsOnly and smarts and _ch.compile_smarts(smarts).atom_count < 2:
            raise NotImplementedError("completeRingsOnly with a result of one atom")
        return MCSResult(smarts, canceled)


# -- reactions ------------------------------------------------------------------

class ChemicalReaction:
    """A reaction read from SMARTS; ``RunReactants`` returns sanitized products."""

    def __init__(self, smarts: str) -> None:
        parts = smarts.split(">")
        if len(parts) != 3 or parts[1]:
            raise NotImplementedError("only reactions written as reactants>>products")
        self._smarts = smarts
        self._reactant_count = _count_templates(parts[0])

    def GetNumReactantTemplates(self) -> int:
        return self._reactant_count

    def RunReactants(self, reactants, maxProducts: int = 1000) -> tuple:
        _refuse("maxProducts", maxProducts, 1000)
        result = _ch.run_smirks_checked(
            self._smarts, [_native(m) for m in reactants], rdkit_compat=True)
        if result["status"] in ("typed_refusal", "typed_unsupported"):
            raise NotImplementedError(str(result.get("reason")))
        return tuple(tuple(_wrap(p) for p in products) for products in result.get("products", []))


def _count_templates(reactants: str) -> int:
    depth, count = 0, 1
    for char in reactants:
        depth += (char in "([") - (char in ")]")
        count += char == "." and depth == 0
    return count


def ReactionFromSmarts(SMARTS: str, *args, **kwargs) -> ChemicalReaction:
    _refuse_any(args, kwargs)
    return ChemicalReaction(SMARTS)


# -- logging ---------------------------------------------------------------------

class _Logger:
    def setLevel(self, level: int) -> None:
        pass


class RDLogger:
    """``rdkit.RDLogger``. chematic writes no log, so these calls do nothing."""

    DEBUG, INFO, WARNING, ERROR, CRITICAL = 10, 20, 30, 40, 50

    @staticmethod
    def DisableLog(spec: str) -> None:
        pass

    @staticmethod
    def EnableLog(spec: str) -> None:
        pass

    @staticmethod
    def logger() -> _Logger:
        return _Logger()
