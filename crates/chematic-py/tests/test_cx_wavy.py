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


@pytest.mark.parametrize('kind', ['&1', 'o1', 'a'])
def test_enhanced_stereo_group_with_coordinates_and_wave(kind):
    Chem = pytest.importorskip('rdkit.Chem')
    prefix = ('C[C@H](F)C(O)Cl |(1.40432,-0.164007,0.149146;'
              '0.198588,0.326738,-0.609466;0.137733,1.70435,-0.355314;'
              '-1.09235,-0.270811,-0.0987908;-1.21638,0.092116,1.22857;'
              '-1.1382,-2.03632,-0.2716),wU:1.0,w:3.3,')
    source = prefix + kind + ':1|'
    before = Chem.MolFromSmiles(source)
    assert before is not None
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    after = Chem.MolFromSmiles(output)
    assert after is not None and after.GetNumConformers() == 1
    assert Chem.MolToSmiles(after) == Chem.MolToSmiles(before)
    assert [(str(g.GetGroupType()), len(g.GetAtoms())) for g in after.GetStereoGroups()] == [
        (str(g.GetGroupType()), len(g.GetAtoms())) for g in before.GetStereoGroups()
    ]
    assert Chem.MolToCXSmiles(after) == Chem.MolToCXSmiles(before)


def test_enhanced_stereo_group_rejects_removed_member():
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('C[C@H](F)[C@H](O)Cl |&1:1,3,w:3.3|')
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('C[C@H](F)C(O)Cl |&1:1,3|')


@pytest.mark.parametrize('source', [
    'C[C@H](F)[C@@H](O)Cl |&1:1,3|',
    'C[C@H](F)[C@@H](O)Cl |o1:1,3|',
    'C[C@H](F)[C@@H](O)Cl |a:1,3|',
    'C[C@H](F)[C@@H](O)Cl |&1:1,o1:3|',
    'C[C@H]1CCC[C@H]1F |&1:1,5|',
    'F[C@H]1CC[C@@H](O)C1 |o1:1,4|',
])
def test_enhanced_stereo_groups_rdkit_readback(source):
    Chem = pytest.importorskip('rdkit.Chem')
    expected = Chem.MolFromSmiles(source)
    actual = Chem.MolFromSmiles(chematic.normalize_cxsmiles_wavy_checked(source))
    assert expected is not None and actual is not None
    assert Chem.MolToCXSmiles(actual) == Chem.MolToCXSmiles(expected)


@pytest.mark.parametrize('source', [
    'CC |w:0.99|',
    'CC |w:2.0|',
    'CC |w:bad|',
    'CC |w:|',
    'CC |w:0|',
    'CC |Z:99|',
])
def test_checked_normalization_rejects_invalid_or_unsupported_bond_fields(source):
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked(source)


def test_lenient_parser_still_accepts_invalid_bond_annotation():
    mol, _ = chematic.from_cxsmiles('CC |w:0.99|')
    assert mol.atom_count == 2


@pytest.mark.parametrize('source', [
    'C~O |Z:0|',
    'CC(~O)N |Z:1|',
    'C1CCCCC1 |Z:5|',
    'C~C~O |Z:0,1|',
    'CC(~O)N |(0,0,0;1,0,0;2,0,0;1,1,0),Z:1,$C1;C2;O3;N4$|',
])
def test_zero_bonds_survive_checked_normalization_in_rdkit(source):
    Chem = pytest.importorskip('rdkit.Chem')
    before = Chem.MolFromSmiles(source)
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    after = Chem.MolFromSmiles(output)
    assert before is not None and after is not None
    assert Chem.MolToCXSmiles(after) == Chem.MolToCXSmiles(before)
    assert sum(b.GetBondType() == Chem.BondType.ZERO for b in before.GetBonds()) == sum(
        b.GetBondType() == Chem.BondType.ZERO for b in after.GetBonds()
    )


@pytest.mark.parametrize('source', ['CC |Z:99|', 'CCC |Z:0,0|', 'CC |Z:|', 'CC |Z:0,w:0.0|'])
def test_invalid_or_conflicting_zero_bonds_are_rejected(source):
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked(source)


@pytest.mark.parametrize('source', [
    'N[Cu+2] |C:0.0|',
    'N[Cu+2] |C:1.0|',
    'N[Cu+2]O |C:0.0,2.1|',
    'CN[Cu+2] |C:1.1,Z:0|',
    'C~N(C)C[C-]12[Fe+2]3456789([C]1=[C]3[C]4=[C]25)[C-]1[C]6=[C]7[C]8=[C]91 |C:4.4,Z:0|',
])
def test_dative_bonds_survive_checked_normalization_in_rdkit(source):
    Chem = pytest.importorskip('rdkit.Chem')
    before = Chem.MolFromSmiles(source)
    assert before is not None
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    after = Chem.MolFromSmiles(output)
    assert after is not None
    assert Chem.MolToCXSmiles(after) == Chem.MolToCXSmiles(before)


@pytest.mark.parametrize('source', [
    'N[Cu+2] |C:0.99|', 'N[Cu+2] |C:9.0|', 'N[Cu+2] |C:0|',
    'N[Cu+2] |C:|', 'N[Cu+2] |C:0.0,1.0|', 'N[Cu+2] |C:0.0,Z:0|',
    'N[Cu+2] |Z:0,C:0.0|',
])
def test_invalid_dative_fields_are_rejected(source):
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked(source)


@pytest.mark.parametrize('source', [
    'N->1CC[C@H](F)[Fe]1',
    '[NH3]->[Cu+2]<-N[C@@H](F)Cl',
    'F/C=C/N->[Pt+2]',
])
def test_mapped_dative_stereo_survives_reverse_atom_order(source):
    Chem = pytest.importorskip('rdkit.Chem')
    mol = Chem.MolFromSmiles(source)
    assert mol is not None
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    cx = Chem.MolToCXSmiles(mol, canonical=False)
    before = Chem.MolFromSmiles(cx)
    after = Chem.MolFromSmiles(chematic.normalize_cxsmiles_wavy_checked(cx))
    assert before is not None and after is not None
    assert Chem.MolToCXSmiles(before) == Chem.MolToCXSmiles(after)
