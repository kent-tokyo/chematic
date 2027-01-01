import pytest

import chematic

ALANINE = """


  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.8700   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.8700   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.8700   -1.5000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.7300    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  1
  1  4  1  0
  4  5  2  0
  4  6  1  0
M  END
"""


def test_drawing_inchi_keeps_the_wedge():
    inchi = chematic.standard_inchi_from_mol_block(ALANINE)
    assert "/t2-/m" in inchi
    assert chematic.standard_inchi_from_mol_block(ALANINE.encode()) == inchi


def test_report_gives_each_path():
    report = chematic.inchi_path_report(ALANINE)
    assert report["drawing"] == chematic.standard_inchi_from_mol_block(ALANINE)
    assert isinstance(report["differs"], bool)
    assert {"drawing", "graph", "positions"} <= set(report)


def test_unreadable_block():
    with pytest.raises(ValueError):
        chematic.standard_inchi_from_mol_block("not a molfile")
    assert chematic.inchi_path_report("not a molfile")["drawing"] is None
