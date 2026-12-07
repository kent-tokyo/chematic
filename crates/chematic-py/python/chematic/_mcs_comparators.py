"""Typed names for the native MCS modes; legacy string values remain accepted."""
from enum import Enum
from typing import Literal, Union


class McsAtomCompare(str, Enum):
    """Native MCS atom comparison modes.

    ELEMENTS requires the same atomic number. ANY_HEAVY_ATOM ignores element
    identity but excludes hydrogen. ANY allows all atoms, including hydrogen.
    RDKIT_ANY_HEAVY_ATOM also permits explicit H-to-H matches, following
    RDKit's CompareAnyHeavyAtom. ISOTOPES matches atoms by isotope label
    only (unlabeled = 0), like RDKit's CompareIsotopes. These are native
    comparator choices, not RDKit comparator subclass adapters.
    """

    ELEMENTS = "elements"
    ANY_HEAVY_ATOM = "any_heavy_atom"
    RDKIT_ANY_HEAVY_ATOM = "rdkit_any_heavy_atom"
    ANY = "any"
    ISOTOPES = "isotopes"


class McsBondCompare(str, Enum):
    """Native MCS bond comparison modes.

    ORDER_OR_AROMATIC requires equal normalized bond order (Up/Down become
    Single), like RDKit ``CompareOrderExact``. ORDER is RDKit ``CompareOrder``
    (RDKit's default): single and aromatic bonds may match each other.
    ANY ignores bond order while retaining required connectivity.
    """

    ORDER_OR_AROMATIC = "order_or_aromatic"
    ORDER = "order"
    ANY = "any"


class McsRingCompare(str, Enum):
    """RDKit FMCS ``RingCompare`` for partially matched fused rings.

    IGNORE applies no ring-fusion check (RDKit ``IgnoreRingFusion``).
    PERMISSIVE rejects an MCS when, against some input, both that input and
    the query input (the fewest-bond input) have a ring whose only missing
    bonds are fusion bonds; STRICT rejects it when either has one, and adds
    RDKit's ring constraints to the SMARTS.
    """

    IGNORE = "ignore"
    PERMISSIVE = "permissive"
    STRICT = "strict"


McsAtomComparison = Union[
    McsAtomCompare,
    Literal["elements", "any_heavy_atom", "rdkit_any_heavy_atom", "any", "isotopes"],
]
McsBondComparison = Union[McsBondCompare, Literal["order_or_aromatic", "order", "any"]]
McsRingComparison = Union[McsRingCompare, Literal["ignore", "permissive", "strict"]]
