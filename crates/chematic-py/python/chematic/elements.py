"""Element properties from the PubChem periodic table snapshot.

Radii are van der Waals radii in pm. Densities are g/cm³ at 0 °C and 1 atm.
The snapshot can include predictions and missing values.
"""
from __future__ import annotations

from .chematic import ElementInfo, element_info


def get(query: str) -> ElementInfo | None:
    """Return an element by English name or symbol, or None when unknown."""
    return element_info(query)
