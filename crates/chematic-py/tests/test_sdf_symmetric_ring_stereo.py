"""Check the reported symmetric oxime examples against RDKit's stereo perception.

These are targeted corpus checks. They establish the stereo interpretation of
these examples under the installed RDKit, not general E/Z correctness.
"""
from pathlib import Path

import pytest
import chematic

Chem = pytest.importorskip("rdkit.Chem")
CORPUS = Path(__file__).resolve().parents[3] / "validation/benchmark_corpora/pdb-ligands-2016h1-v7.sdf"


@pytest.mark.parametrize("name", ["5E4A_5JW", "5E23_L32"])
def test_symmetric_oxime_has_no_rdkit_stereogenic_elements(name):
    text = CORPUS.read_text(encoding="utf-8")
    record = next(row.lstrip("\n") for row in text.split("$$$$") if row.strip() and row.strip().splitlines()[0] == name)
    source = Chem.MolFromMolBlock(record, removeHs=False)
    assert source is not None
    rendered = chematic.from_mol_block(record).smiles
    assert "/" not in rendered and "\\" not in rendered
    actual = Chem.MolFromSmiles(rendered)
    assert actual is not None
    assert len(Chem.FindPotentialStereo(source)) == 0
    assert len(Chem.FindPotentialStereo(actual)) == 0
    assert Chem.MolToSmiles(source, isomericSmiles=True) == Chem.MolToSmiles(actual, isomericSmiles=True)

@pytest.mark.parametrize("smiles", [r"C/C=C1\CC[C@H](C)CC1", r"C/C=C1\CC/C(=C/C)/C1"])
def test_genuine_ring_dependent_double_bond_directions_survive_mol_roundtrip(smiles):
    original = chematic.from_smiles(smiles)
    restored = chematic.from_mol_block(original.to_mol_block()).smiles
    assert "/" in restored or "\\" in restored
    if "@" in smiles:
        assert "@" in restored
