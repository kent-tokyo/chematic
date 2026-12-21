"""Check bridgehead nitrogen geometry through the Python conversion API."""
from pathlib import Path

import chematic


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/cipvs-3d-bridge-n"


def test_convert_bridge_nitrogen_in_both_orders_and_mirrors():
    for order in ("orig", "perm"):
        for suffix in ("", "-v3000", "-mirror"):
            text = (FIXTURES / f"VS132-{order}{suffix}.mol").read_text(encoding="utf-8")
            source = "mol_v3000" if suffix == "-v3000" else "mol"
            expected = (
                "C=4C3=C(C=C(C=4)C)C[N@@]2C1=C(C[N@]3C2)C=C(C=C1)C"
                if suffix == "-mirror"
                else "C=4C3=C(C=C(C=4)C)C[N@]2C1=C(C[N@@]3C2)C=C(C=C1)C"
            )
            assert chematic.convert_format(text, source, "smiles").strip() == expected
