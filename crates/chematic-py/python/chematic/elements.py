"""Element properties from the PubChem periodic table snapshot.

Radii are van der Waals radii in pm. Densities are g/cm³ at 0 °C and 1 atm.
The snapshot can include predictions and missing values.
``outer_shell_electrons`` and ``group_style_valence_electrons`` are different
quantities; the latter is a periodic-table convention, not a bond prediction.

Use ``search(group=17, min_electronegativity=3.0)`` to find matching elements.
"""
from __future__ import annotations

from .chematic import ElementInfo, element_info, search_elements


def get(query: str) -> ElementInfo | None:
    """Return an element by English name or symbol, or None when unknown."""
    return element_info(query)


def search(*, period: int | None = None, group: int | None = None,
           block: str | None = None, category: str | None = None,
           min_electronegativity: float | None = None,
           ranges: dict[str, tuple[float | None, float | None]] | None = None) -> list[ElementInfo]:
    """Return elements matching all supplied conditions in atomic-number order.

    Block is s/p/d/f under the La/Ac group-3 table layout. Missing
    electronegativity does not satisfy a minimum. Periods or groups within
    0–255 but outside their valid ranges and non-finite minimum values return
    no matches. Unknown block names raise ValueError; integers outside 0–255
    cannot be converted to the underlying unsigned byte.
    ``ranges`` maps property names to inclusive ``(minimum, maximum)`` pairs;
    ``None`` leaves a bound open. A pair of ``(None, None)`` requires a known
    value. Unknown properties raise ValueError; invalid bounds match nothing.
    Properties: electronegativity, atomic_radius_pm, ionization_energy_ev,
    electron_affinity_ev, melting_point_k, boiling_point_k, density_g_cm3.
    """
    return search_elements(period=period, group=group, block=block,
                           category=category, min_electronegativity=min_electronegativity,
                           ranges=ranges)
