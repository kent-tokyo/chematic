import pytest
import chematic


def test_wavy_pairs_and_checked_normalization():
    _, meta = chematic.from_cxsmiles('C/C=C/C=C/C |w:3.2|')
    assert meta['wavy_bonds'] == [(2, 3)]
    out = chematic.normalize_cxsmiles_wavy_checked('C/C=C/C=C/C |w:3.2|')
    mol, result = chematic.from_cxsmiles(out)
    assert len(result['wavy_bonds']) == 1
    assert result['wavy_bonds'][0][1] is not None
    assert mol.rdkit_smiles == 'CC=CC=CC'
    _, legacy = chematic.from_cxsmiles('CC |w:0|')
    assert legacy['wavy_bonds'] == [(0, None)]
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('CC |w:0|')
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('C/C=C/C |w:1.1|')
