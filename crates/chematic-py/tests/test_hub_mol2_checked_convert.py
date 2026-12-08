import pytest
import chematic

Chem = pytest.importorskip('rdkit.Chem')


def _read(record):
    if record['format'] == 'mol2':
        return Chem.MolFromMol2Block(record['text'])
    return Chem.MolFromMolBlock(record['text'])


def test_checked_conversion_reports_format_method_and_reason():
    result = chematic.convert_to_mol2_checked('CCO\nC[C@H](O)F\nC[C@H](O)C(F)Cl\n', 'smi')
    records = result['records']
    assert [r['method'] for r in records] == ['plain_mol2', 'mol2_3d', 'mol_v2000']
    assert [r['format'] for r in records] == ['mol2', 'mol2', 'mol']
    assert records[0]['reason'] is None
    assert records[0]['plain_mol2_preserved'] is True
    assert records[1]['plain_mol2_preserved'] is False
    assert 'plain MOL2 read-back identity differs' in records[1]['reason']
    assert '3D MOL2' in records[2]['reason']
    assert result['text'] is None
    assert (result['mol2_records'], result['mol_records'], result['plain_mol2_losses']) == (2, 1, 2)
    for smiles, record in zip(['CCO', 'C[C@H](O)F', 'C[C@H](O)C(F)Cl'], records):
        mol = _read(record)
        assert mol is not None
        assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_checked_conversion_all_mol2_returns_file_text_and_refuses_without_fallback():
    result = chematic.convert_to_mol2_checked('CCO\nc1ccccc1\n', 'smi')
    assert result['text'].count('@<TRIPOS>MOLECULE') == 2
    refused = chematic.convert_to_mol2_checked('[13CH4]', 'smi', allow_mol_fallback=False)
    assert refused['records'][0]['format'] is None
    assert refused['refused_records'] == 1
    with pytest.raises(ValueError):
        chematic.convert_to_mol2_checked('CC', 'smi', max_seeds=0)
