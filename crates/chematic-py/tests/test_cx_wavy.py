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
        chematic.normalize_cxsmiles_wavy_checked('CC |(0,0,0;1,0,0),wU:2.0|')
    with pytest.raises(ValueError):
        chematic.from_cxsmiles('CC |(nan,0,0;1,0,0)|')


def test_coordinate_wavy_readback_with_rdkit():
    Chem = pytest.importorskip('rdkit.Chem')
    source = 'CC(O)F |(-0.971305,0.0852653,0.329432;0.4055,0.153739,-0.295734;1.42722,-0.137101,0.594694;0.399177,-0.797939,-1.31395),w:1.0|'
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    mol = Chem.MolFromSmiles(output)
    assert mol is not None and mol.GetNumConformers() == 1
    assert Chem.MolToSmiles(mol) == 'CC(O)F'


def test_specified_and_unspecified_centers_with_coordinates():
    Chem = pytest.importorskip('rdkit.Chem')
    source = 'C[C@H](F)C(O)Cl |(1.40432,-0.164007,0.149146;0.198588,0.326738,-0.609466;0.137733,1.70435,-0.355314;-1.09235,-0.270811,-0.0987908;-1.21638,0.092116,1.22857;-1.1382,-2.03632,-0.2716),wU:1.0,w:3.3|'
    _, meta = chematic.from_cxsmiles(source)
    assert meta['wedges'] == [(1, 0, True)]
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    mol = Chem.MolFromSmiles(output)
    assert mol is not None and mol.GetNumConformers() == 1
    assert Chem.MolToSmiles(mol) == 'C[C@H](F)C(O)Cl'
    _, after = chematic.from_cxsmiles(output)
    assert len(after['wedges']) == 1 and len(after['wavy_bonds']) == 1


def test_cx_ring_closure_bond_indices_with_coordinates():
    Chem = pytest.importorskip('rdkit.Chem')
    AllChem = pytest.importorskip('rdkit.Chem.AllChem')
    smiles = 'Cc1cc(-n2ncc(=O)[nH]c2=O)cc(C)c1C(O)c1ccc(Cl)cc1'
    source = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(source, randomSeed=42) == 0
    source = Chem.RemoveHs(source)
    cx = Chem.MolToCXSmiles(source, canonical=False)
    # RDKit's CX bond index counts ring closures in textual order and differs
    # from the post-parse RDKit graph bond index for this stereocenter.
    marked = cx[:-1] + ',w:16.17|'
    before = Chem.MolFromSmiles(marked)
    assert before is not None and Chem.MolToSmiles(before) == Chem.MolToSmiles(source)
    output = chematic.normalize_cxsmiles_wavy_checked(marked)
    after = Chem.MolFromSmiles(output)
    assert after is not None and Chem.MolToSmiles(after) == Chem.MolToSmiles(source)
    assert after.GetNumConformers() == 1
