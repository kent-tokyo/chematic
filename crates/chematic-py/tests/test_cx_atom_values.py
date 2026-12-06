import chematic
import pytest


def test_atom_values_are_distinct_from_labels_and_normalize():
    Chem = pytest.importorskip('rdkit.Chem')
    source = 'CO |$C1;O2$,$_AV:a&#59;b;x&#58;y$|'
    _, meta = chematic.from_cxsmiles(source)
    assert meta['atom_labels'] == ['C1', 'O2']
    assert meta['atom_values'] == ['a;b', 'x:y']
    before = Chem.MolFromSmiles(source)
    output = chematic.normalize_cxsmiles_wavy_checked(source)
    after = Chem.MolFromSmiles(output)
    assert before is not None and after is not None
    for old, new in zip(before.GetAtoms(), after.GetAtoms()):
        assert old.GetProp('atomLabel') == new.GetProp('atomLabel')
        assert old.GetProp('molFileValue') == new.GetProp('molFileValue')


def test_atom_values_empty_repeated_and_conflicting_property():
    _, meta = chematic.from_cxsmiles('CO |$_AV:a;b$,$_AV:c;$|')
    assert meta['atom_values'] == ['c', 'b']
    _, meta = chematic.from_cxsmiles('CO')
    assert meta['atom_values'] is None
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('CO |$_AV:a;b;c$|')
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked('CO |$_AV:a;b$,atomProp:0.molFileValue.c|')


@pytest.mark.parametrize('source', [
    'CO |$_AV:&#36;;&#92;$|',
    'CO |$_AV:a&#38;b;x&#44;y$|',
    'CO |$_AV:a&#46;b;x&#124;y$|',
    'CO |$C1;O2$,$_AV:alpha;beta$|',
])
def test_atom_values_numeric_entities_match_rdkit(source):
    Chem = pytest.importorskip('rdkit.Chem')
    before = Chem.MolFromSmiles(source)
    after = Chem.MolFromSmiles(chematic.normalize_cxsmiles_wavy_checked(source))
    assert before is not None and after is not None
    assert [dict(a.GetPropsAsDict()) for a in before.GetAtoms()] == [
        dict(a.GetPropsAsDict()) for a in after.GetAtoms()
    ]


def test_atom_values_with_geometry_wave_and_stereo_group():
    Chem = pytest.importorskip('rdkit.Chem')
    source = ('C[C@H](F)C(O)Cl |(1.40432,-0.164007,0.149146;'
              '0.198588,0.326738,-0.609466;0.137733,1.70435,-0.355314;'
              '-1.09235,-0.270811,-0.0987908;-1.21638,0.092116,1.22857;'
              '-1.1382,-2.03632,-0.2716),wU:1.0,w:3.3,&1:1,$_AV:first;;;;;last$|')
    before = Chem.MolFromSmiles(source)
    after = Chem.MolFromSmiles(chematic.normalize_cxsmiles_wavy_checked(source))
    assert before is not None and after is not None
    assert Chem.MolToCXSmiles(after) == Chem.MolToCXSmiles(before)


@pytest.mark.parametrize('source', [
    'CO |$a&#59;b;O$,atomProp:0.k&#46;ey.v&#58;al,$_AV:x;y$|',
    'CO |$a&#38;b;x&#44;y$,atomProp:0.key.a&#124;b|',
    'CO |$a&#36;b;x&#92;y$,atomProp:0.key.a&#59;b|',
])
def test_label_and_property_entities_match_rdkit(source):
    Chem = pytest.importorskip('rdkit.Chem')
    before = Chem.MolFromSmiles(source)
    after = Chem.MolFromSmiles(chematic.normalize_cxsmiles_wavy_checked(source))
    assert before is not None and after is not None
    assert [dict(a.GetPropsAsDict()) for a in before.GetAtoms()] == [
        dict(a.GetPropsAsDict()) for a in after.GetAtoms()
    ]


@pytest.mark.parametrize('source', [
    'CC |Sg:n:0,1:foo|',
    'CO |$a;b$,m:0:1|',
    'CC |^1:0,1|',
    'CC |^9:0|',
])
def test_checked_normalizer_rejects_unrecognized_or_unhandled_fields(source):
    with pytest.raises(ValueError, match='unsupported or unrecognized CX field'):
        chematic.normalize_cxsmiles_wavy_checked(source)


def test_lenient_parser_still_accepts_unknown_fields():
    molecule, _ = chematic.from_cxsmiles('CC |m:0:1|')
    assert molecule.atom_count == 2


@pytest.mark.parametrize('source', [
    'CO |$a;b;c$|',
    'CO |$a&#999999999;;O$|',
    'CO |atomProp:2.key.value|',
    'CO |atomProp:0.key|',
    'CO |atomProp:0..value|',
    'CO |atomProp:0.key.&#0;|',
    'CO |^1:2|',
    'CO |^1:0,^2:0|',
])
def test_checked_normalizer_rejects_invalid_atom_metadata(source):
    with pytest.raises(ValueError):
        chematic.normalize_cxsmiles_wavy_checked(source)
