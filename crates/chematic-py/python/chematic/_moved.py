"""Deprecation notice for the modules that moved to the ``chemilva`` package."""
from __future__ import annotations

import warnings


def warn_moved(old: str, new: str) -> None:
    """Warn at the caller of the public function or constructor."""
    warnings.warn(
        f"{old} moved to the chemilva package and will be removed from chematic "
        f"in a future release; use {new} (pip install chemilva)",
        DeprecationWarning,
        stacklevel=3,
    )
