"""RXN V3000 round trip keeps stereo (RDKit #9764 behaviour area)."""

import chematic
import pytest


def _canon(rxn: str) -> str:
    return chematic.normalize_reaction_cxsmiles(rxn, canonical=True)


@pytest.mark.parametrize(
    "rxn",
    [
        "F[C@](Cl)(Br)I>>F[C@@](Cl)(Br)I",
        "[C@H:1](F)(Cl)Br.[OH-:2]>>[C@@H:1](F)(Cl)[OH:2]",
        "C/C=C/C>>C/C=C\\C",
        "O.C[C@H](O)CC>>CCC(C)=O |&1:2|",
        "C[C@H](O)CC>>C[C@@H](O)CC |o1:1,&2:6|",
    ],
)
def test_v3000_round_trip_keeps_stereo(rxn):
    block = chematic.to_rxn_file(rxn, v3000=True)
    assert block.startswith("$RXN V3000\n")
    assert _canon(chematic.from_rxn_file(block)) == _canon(rxn)


def test_v3000_agents():
    block = chematic.to_rxn_file("CC=O>[Na+].[BH4-]>CCO", v3000=True)
    assert "M  V30 COUNTS 1 1 2\n" in block
    assert chematic.from_rxn_file(block).count(">") == 2


def test_v2000_default_unchanged():
    block = chematic.to_rxn_file("CC>>CO")
    assert block.startswith("$RXN\n")
