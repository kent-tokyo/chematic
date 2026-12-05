"""Hydrogen expansion and 3D regression for partially aromatic inputs."""
import math
import platform
import sys

import chematic
import pytest

FUSED = "NN1C(=O)c2c(cc3ccc[c]c3n[C@H]3CC[C@@H](n4cc2c2ccccc24)O3)C1=O"


@pytest.mark.parametrize(
    "smiles,expected_atoms",
    [("c1cc-ncc1", 11), ("c1cc-pcc1", 11), ("c1ccccc1", 12),
     ("[nH]1cccc1", 10), (FUSED, 47)],
)
def test_explicit_hydrogen_expansion(smiles, expected_atoms):
    mol = chematic.from_smiles(smiles)
    expanded = mol.add_hydrogens()
    assert expanded.atom_count == expected_atoms
    if smiles == FUSED:
        expected = [{"atom_idx": 14, "descriptor": "R"}, {"atom_idx": 17, "descriptor": "S"}]
        assert mol.cip_stereo() == expected
        assert expanded.cip_stereo() == expected


@pytest.mark.skipif(
    sys.platform != "darwin" or platform.machine() != "arm64",
    reason="fixed-seed fused-ring embedding verified on macOS arm64",
)
def test_fused_ring_embeds_after_hydrogen_expansion():
    mol = chematic.from_smiles(FUSED).add_hydrogens()
    coords = mol.rdkit_embed(random_seed=42)
    assert len(coords) == mol.atom_count == 47
    assert all(math.isfinite(value) for point in coords for value in point)
