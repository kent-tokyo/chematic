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
