"""RDKit-compatible BRICS and RECAP decomposition.

Same results as ``rdkit.Chem.BRICS.BRICSDecompose`` and
``rdkit.Chem.Recap.RecapDecompose`` (fragment SMILES are RDKit canonical
SMILES with ``[n*]`` attachment labels).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

if TYPE_CHECKING:
    from . import Mol
else:
    from .chematic import Mol, _brics_decompose, _recap_decompose


def brics_decompose(
    mol: "Mol",
    min_fragment_size: int = 1,
    keep_non_leaf_nodes: bool = False,
    single_pass: bool = False,
    only_use_reactions: Optional[Iterable[Tuple[int, int]]] = None,
    return_mols: bool = False,
) -> Union[List[str], List["Mol"]]:
    """``BRICS.BRICSDecompose``: fragments sorted by SMILES.

    ``return_mols=True`` returns the fragment molecules in the same order.
    """
    rows = _brics_decompose(
        mol,
        min_fragment_size,
        keep_non_leaf_nodes,
        single_pass,
        None if only_use_reactions is None else [tuple(x) for x in only_use_reactions],
    )
    if return_mols:
        return [m for _, m in rows]
    return [s for s, _ in rows]


class RecapHierarchyNode:
    """One RECAP node with RDKit's ``RecapHierarchyNode`` API."""

    __slots__ = ("smiles", "mol", "children", "parents")

    def __init__(self, smiles: str, mol: "Mol") -> None:
        self.smiles = smiles
        self.mol = mol
        self.children: Dict[str, "RecapHierarchyNode"] = {}
        self.parents: Dict[str, "RecapHierarchyNode"] = {}

    def _collect(self, res: Dict[str, "RecapHierarchyNode"], terminal_only: bool) -> None:
        seen: Set[int] = set()
        stack = [self]
        while stack:
            node = stack.pop()
            for smi, child in node.children.items():
                if not terminal_only or not child.children:
                    res[smi] = child
                if id(child) not in seen:
                    seen.add(id(child))
                    stack.append(child)

    def get_all_children(self) -> Dict[str, "RecapHierarchyNode"]:
        """Every descendant, keyed by SMILES (``GetAllChildren``)."""
        res: Dict[str, RecapHierarchyNode] = {}
        self._collect(res, False)
        return res

    def get_leaves(self) -> Dict[str, "RecapHierarchyNode"]:
        """Terminal descendants keyed by SMILES: the RECAP fragments (``GetLeaves``)."""
        res: Dict[str, RecapHierarchyNode] = {}
        self._collect(res, True)
        return res

    def get_ultimate_parents(self) -> List["RecapHierarchyNode"]:
        """Root nodes that contain this node (``getUltimateParents``)."""
        if not self.parents:
            return [self]
        res: List[RecapHierarchyNode] = []
        for p in self.parents.values():
            for up in p.get_ultimate_parents():
                if up not in res:
                    res.append(up)
        return res

    GetAllChildren = get_all_children
    GetLeaves = get_leaves
    getUltimateParents = get_ultimate_parents

    def __repr__(self) -> str:
        return f"RecapHierarchyNode({self.smiles!r}, children={len(self.children)})"


def recap_decompose(
    mol: "Mol",
    min_fragment_size: int = 0,
    only_use_reactions: Optional[Sequence[int]] = None,
) -> RecapHierarchyNode:
    """``Recap.RecapDecompose``: the hierarchy root; ``get_leaves()`` gives
    the standard RECAP fragments."""
    rows = _recap_decompose(
        mol,
        min_fragment_size,
        None if only_use_reactions is None else list(only_use_reactions),
    )
    nodes = [RecapHierarchyNode(smi, m) for smi, m, _, _ in rows]
    for node, (_, _, children, parents) in zip(nodes, rows):
        for c in children:
            node.children[nodes[c].smiles] = nodes[c]
        for p in parents:
            node.parents[nodes[p].smiles] = nodes[p]
    return nodes[0]
