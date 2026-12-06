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


def test_coordinate_and_wavy_round_trip():
    source = 'CC(O)F |(1,2,3;4,5,6;7,8,9;10,11,12),w:1.0|'
    _, meta = chematic.from_cxsmiles(source)
    assert meta['coordinates'] == [(1., 2., 3.), (4., 5., 6.), (7., 8., 9.), (10., 11., 12.)]
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    _, after = chematic.from_cxsmiles(output)
    assert len(after['coordinates']) == 4
    assert len(after['wavy_bonds']) == 1
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('CC |(0,0,0;1,0,0),wU:0.0|')
    with pytest.raises(ValueError):
        chematic.from_cxsmiles('CC |(nan,0,0;1,0,0)|')


def test_coordinate_wavy_readback_with_rdkit():
    Chem = pytest.importorskip('rdkit.Chem')
    source = 'CC(O)F |(-0.971305,0.0852653,0.329432;0.4055,0.153739,-0.295734;1.42722,-0.137101,0.594694;0.399177,-0.797939,-1.31395),w:1.0|'
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    mol = Chem.MolFromSmiles(output)
    assert mol is not None and mol.GetNumConformers() == 1
    assert Chem.MolToSmiles(mol) == 'CC(O)F'
