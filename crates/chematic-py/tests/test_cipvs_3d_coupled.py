"""Python conversion agrees with independently graded coupled stereo fixtures."""
from pathlib import Path

import chematic


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/cipvs-3d-coupled"


def test_convert_3d_mol_and_v3000_preserves_coupled_stereo():
    for line in (FIXTURES / "graded.tsv").read_text(encoding="utf-8").splitlines():
        name, order, expected = line.split("\t")
        text = (FIXTURES / f"{name}-{order}.mol").read_text(encoding="utf-8")
        source = "mol_v3000" if order.endswith("-v3000") else "mol"
        assert chematic.convert_format(text, source, "smiles").strip() == expected, (name, order)
