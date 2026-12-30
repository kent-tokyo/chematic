"""A complete, storable description of how a fingerprint was made."""

from __future__ import annotations

from typing import Any, Optional

from .chematic import fingerprint_version

#: Layout of the returned dictionary. Raised when a key is added or changes meaning.
SPEC_SCHEMA = 1
#: The RDKit release whose Morgan bits ``rdkit_ecfp4`` and ``rdkit_morgan`` reproduce.
_RDKIT_RELEASE = "2026.09.3"

# name -> (api, form, radius, n_bits, use_chirality, use_features)
_FIXED: dict[str, tuple[str, str, Optional[int], int, bool, bool]] = {
    "ecfp4": ("Mol.ecfp4", "bits", 2, 2048, False, False),
    "ecfp6": ("Mol.ecfp6", "bits", 3, 2048, False, False),
    "ecfp4_chiral": ("Mol.ecfp4_chiral", "bits", 2, 2048, True, False),
    "fcfp4": ("Mol.fcfp4", "bits", 2, 2048, False, True),
    "maccs": ("Mol.maccs", "bits", None, 166, False, False),
    "topo_path": ("Mol.topo_path_fp_numpy", "bits", None, 2048, False, False),
    "rdkit_ecfp4": ("Mol.rdkit_ecfp4_numpy", "bits", 2, 2048, False, False),
    "mhfp": ("Mol.mhfp", "minhash", None, 128, False, False),
    "layered_fp": ("Mol.layered_fp_layers", "layers", None, 2048, False, False),
    "erg": ("Mol.erg", "bits", None, 2048, False, False),
}
_MORGAN_RADII = (0, 1, 2, 3)
_MORGAN_SIZES = (128, 256, 512, 1024, 2048)


def fingerprint_spec(
    name: str,
    *,
    radius: Optional[int] = None,
    n_bits: Optional[int] = None,
    use_chirality: Optional[bool] = None,
    use_features: Optional[bool] = None,
) -> dict[str, Any]:
    """Describe a fingerprint so that it can be stored next to its bits.

    The result is JSON-serialisable. Two fingerprints may be compared only if
    their specs are equal. ``bits_version`` is :func:`fingerprint_version`, so
    it changes when a release changes the bits of some molecule.

    ``name`` is one of the ``Mol`` method names accepted by
    :func:`fingerprint_version`, whose settings are fixed, or
    ``"rdkit_morgan"``: the Morgan functions of ``chematic.rdkit_compat``, which
    return RDKit's bits and accept ``radius`` (0-3, default 2), ``n_bits``
    (128-2048 in powers of two, default 2048), ``use_chirality`` and
    ``use_features``. Before 1.4.0 those functions returned other bits, and
    1.3 wrote no spec: recompute fingerprints that have none.

    A setting that the fingerprint does not have raises ``ValueError``.

        >>> chematic.fingerprint_spec("ecfp4")["n_bits"]
        2048
        >>> chematic.fingerprint_spec("rdkit_morgan", radius=3)["radius"]
        3
    """
    given = {
        "radius": radius,
        "n_bits": n_bits,
        "use_chirality": use_chirality,
        "use_features": use_features,
    }
    if name == "rdkit_morgan":
        radius = 2 if radius is None else radius
        n_bits = 2048 if n_bits is None else n_bits
        if radius not in _MORGAN_RADII:
            raise ValueError(f"radius must be one of {_MORGAN_RADII}, got {radius}")
        if n_bits not in _MORGAN_SIZES:
            raise ValueError(f"n_bits must be one of {_MORGAN_SIZES}, got {n_bits}")
        return _spec(
            name, "rdkit_compat.Morgan", "bits", radius, n_bits,
            bool(use_chirality), bool(use_features),
            fingerprint_version("rdkit_ecfp4"),
        )
    fixed = _FIXED.get(name)
    if fixed is None:
        known = ", ".join([*_FIXED, "rdkit_morgan"])
        raise ValueError(f"unknown fingerprint name: {name} (known: {known})")
    settings = dict(zip(("radius", "n_bits", "use_chirality", "use_features"), fixed[2:]))
    for key, value in given.items():
        if value is not None and value != settings[key]:
            raise ValueError(f"{name} has {key}={settings[key]}; it cannot be changed")
    return _spec(name, *fixed, fingerprint_version(name))


def _spec(
    name: str,
    api: str,
    form: str,
    radius: Optional[int],
    n_bits: int,
    use_chirality: bool,
    use_features: bool,
    bits_version: int,
) -> dict[str, Any]:
    return {
        "schema": SPEC_SCHEMA,
        "name": name,
        "api": api,
        "form": form,
        "radius": radius,
        "n_bits": n_bits,
        "use_chirality": use_chirality,
        "use_features": use_features,
        "bits_version": bits_version,
        "rdkit": _RDKIT_RELEASE if name.startswith("rdkit_") else None,
    }
