from pathlib import Path

import chematic
import pytest


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures" / "cipvs-3d-alkene"


@pytest.mark.parametrize("order", ["orig", "perm"])
def test_opt_in_reports_unresolved_input_wedges(order):
    text = (FIXTURES / f"VS254-{order}.2d.mol").read_text(encoding="utf-8")
    legacy = chematic.convert_checked(text, "mol", "smi", policy="report_only")
    assert legacy["accepted"] == 1
    # The graph-only comparison has already discarded the ambiguous notation.
    assert chematic.convert_checked(text, "mol", "smi")["accepted"] == 1
    result = chematic.convert_checked(text, "mol", "smi", check_input_stereo=True)
    assert result["accepted"] == 0
    assert result["rejected"] == 1
    assert result["output"] == ""
    aspect = next(a for a in result["records"][0]["diff"]["aspects"] if a["aspect"] == "tetrahedral_stereo")
    assert aspect["status"] in {"unverified", "lost", "changed"}
    assert "DegenerateGeometry" in aspect["detail"]
    assert len(aspect["source_atoms"]) == 2
    report = chematic.convert_checked(text, "mol", "smi", policy="report_only", check_input_stereo=True)
    assert report["accepted"] == 1
    assert not report["records"][0]["diff"]["same"]


def test_unsupported_input_fails_closed():
    with pytest.raises(ValueError, match="only for MOL/SDF"):
        chematic.convert_checked("CCO\n", "smi", "sdf", check_input_stereo=True)
    text = (FIXTURES / "VS254-orig.3d.mol").read_text(encoding="utf-8")
    with pytest.raises(ValueError, match="supports 2D only"):
        chematic.convert_checked(text, "mol", "smi", check_input_stereo=True)
