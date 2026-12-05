"""Keep tetrahedral stereo adjacent to dative bonds in V3000 round trips."""

import pytest
import chematic


@pytest.mark.parametrize("smiles", [
    "N->[C@H](F)Cl",
    "N->[C@@H](F)Cl",
    "N->[C@](F)(Cl)Br",
    "N->[C@@](F)(Cl)Br",
    "O=C(O)->[C@H](CC#[C][Sn]1=[CH]C=CC=[C]1F)NCP(=O)(O)O",
    "O[C@@H]1CCC2CN3CCc4cc5c(cc4[C@@H]3C[C@H]2(->[Zn])C1)OCO5",
    "Br.NC->[C@@H](O)C[O](N)->[Pt]",
    "CC1O[C@@H](O->[C@H]2C[C@](O)(CO)Cc3c(O)c4c(c(O)c32)C(=O)c2ccccc2C4=O)C[C@@H](O)[C@@H]1N=[N+]=[N-]",
    "O=C(O)[C@@H]1(->[SnH])C[C@@H](/C=C/CP(=O)(O)O)CCN1",
    "CO[C@H]1CCOP(=O)(N->1)N(CCCl)CCCl",
])
def test_v3000_roundtrip_preserves_dative_stereo(smiles):
    source = chematic.from_smiles(smiles)
    block = source.rdkit_mol_block_2d()
    assert "V3000" in block
    reread = chematic.from_mol_v3000(block)
    assert reread.rdkit_smiles == source.rdkit_smiles


def test_roundtrip_keeps_opposite_enantiomers_distinct():
    for first, second in [
        ("N->[C@H](F)Cl", "N->[C@@H](F)Cl"),
        ("N->[C@](F)(Cl)Br", "N->[C@@](F)(Cl)Br"),
    ]:
        original = [chematic.from_smiles(s) for s in (first, second)]
        reread = [chematic.from_mol_v3000(m.rdkit_mol_block_2d()) for m in original]
        assert original[0].rdkit_smiles != original[1].rdkit_smiles
        assert reread[0].rdkit_smiles != reread[1].rdkit_smiles
