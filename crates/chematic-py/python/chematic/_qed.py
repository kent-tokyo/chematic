"""QED components and weighted rescoring (``rdkit.Chem.QED``)."""

from __future__ import annotations

from collections import namedtuple
from typing import TYPE_CHECKING, Optional, Sequence

if TYPE_CHECKING:
    from . import Mol
else:
    from .chematic import _qed_desirabilities, _qed_from_properties, _qed_properties, _qed_weighted

QEDproperties = namedtuple("QEDproperties", "MW,ALOGP,HBA,HBD,PSA,ROTB,AROM,ALERTS")

WEIGHT_MAX = QEDproperties(0.50, 0.25, 0.00, 0.50, 0.00, 0.50, 0.25, 1.00)
WEIGHT_MEAN = QEDproperties(0.66, 0.46, 0.05, 0.61, 0.06, 0.65, 0.48, 0.95)
WEIGHT_NONE = QEDproperties(1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00)

_NAMED = {"mean": WEIGHT_MEAN, "max": WEIGHT_MAX, "none": WEIGHT_NONE}


def _weights(w) -> list:
    if isinstance(w, str):
        try:
            w = _NAMED[w.lower()]
        except KeyError:
            raise ValueError("weights must be 'mean', 'max', 'none' or 8 numbers") from None
    values = [float(x) for x in w]
    if len(values) != 8:
        raise ValueError("weights must have 8 entries (MW, ALOGP, HBA, HBD, PSA, ROTB, AROM, ALERTS)")
    return values


def qed_properties(mol: "Mol") -> QEDproperties:
    """``QED.properties(mol)``: the eight QED inputs."""
    return QEDproperties(*_qed_properties(mol))


def qed_desirabilities(properties: Sequence[float]) -> QEDproperties:
    """``QED.ads`` of each property: the eight desirabilities."""
    return QEDproperties(*_qed_desirabilities([float(x) for x in properties]))


def qed_score(
    mol: Optional["Mol"] = None,
    weights="mean",
    properties: Optional[Sequence[float]] = None,
) -> float:
    """``QED.qed(mol, w, qedProperties)``.

    ``weights`` is ``"mean"`` (default), ``"max"``, ``"none"`` or 8 numbers in
    :class:`QEDproperties` order. Pass ``properties`` to rescore without
    recomputing them.
    """
    w = _weights(weights)
    if properties is not None:
        return _qed_from_properties([float(x) for x in properties], w)
    if mol is None:
        raise ValueError("You need to provide a mol argument.")
    return _qed_weighted(mol, w)
