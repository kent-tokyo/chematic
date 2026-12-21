"""Wedge-defined phosphine stereo survives Python format conversion."""
from pathlib import Path

import chematic


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/cipvs-2d-phosphine"


def test_phosphine_from_mol_v3000_and_cdxml():
    for order in ("orig", "perm"):
        for suffix, source in ((".mol", "mol"), ("-v3000.mol", "mol_v3000"),
                               (".cdxml", "cdxml"), ("-mirror.mol", "mol")):
            text = (FIXTURES / f"VS138-{order}{suffix}").read_text(encoding="utf-8")
            expected = ("C=1C=C(C=CC=1)[P@@](C)CCC" if suffix == "-mirror.mol"
                        else "C=1C=C(C=CC=1)[P@](C)CCC")
            assert chematic.convert_format(text, source, "smiles").strip() == expected


def test_phosphorus_in_asymmetric_ring_from_mol():
    for order in ("0", "4"):
        for suffix, source in ((".mol", "C1C[P@](C=C1)C2=CC=CC=C2"),
                               ("-mirror.mol", "C1C[P@@](C=C1)C2=CC=CC=C2")):
            text = (FIXTURES / f"pubchem-565349-{order}{suffix}").read_text(encoding="utf-8")
            assert chematic.convert_format(text, "mol", "smiles").strip() == (
                chematic.convert_format(source, "smiles", "smiles").strip()
            )
