"""MmcifStructure.sasa against FreeSASA-identical reference totals."""

import gzip
from pathlib import Path

import pytest

import chematic

FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures"


def structure(name):
    return chematic.MmcifStructure.from_text(gzip.open(FIXTURES / name, "rt").read())


def test_crambin_total_and_breakdown():
    st = structure("mmcif_macromolecule/1crn.cif.gz")
    result = st.sasa(st.select(kind="polymer", model=1, first_alt=True))
    assert result["total"] == pytest.approx(3001.1318072867543, rel=1e-12)
    assert result["polar"] + result["apolar"] == pytest.approx(result["total"])
    assert result["unclassified"] == 0.0
    atom = result["atoms"][0]
    assert set(atom) == {"atom_index", "radius", "radius_source", "polar", "area"}
    assert atom["radius_source"] == "protor" and atom["polar"] is True
    assert sum(r["total"] for r in result["residues"]) == pytest.approx(result["total"])
    assert result["skipped_hydrogens"] == []


def test_options_and_refusals():
    st = structure("mmcif_macromolecule/4ins.cif.gz")
    with pytest.raises(ValueError, match="alternate location"):
        st.sasa(st.all())
    with pytest.raises(ValueError, match="no SASA radius"):
        st.sasa(st.select(first_alt=True))
    protein = st.select(kind="polymer", first_alt=True)
    small = st.sasa(protein, probe_radius=0.0, sphere_points=200)
    assert small["total"] > 0.0 and small["total"] != st.sasa(protein)["total"]
    with pytest.raises(ValueError, match="sphere_points"):
        st.sasa(protein, sphere_points=0)
    other = structure("mmcif_macromolecule/1crn.cif.gz")
    with pytest.raises(ValueError, match="different MmcifStructure"):
        st.sasa(other.all())
