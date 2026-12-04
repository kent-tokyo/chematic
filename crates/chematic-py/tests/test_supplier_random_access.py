"""Compatibility guarantees for random access to molecule files."""
import pytest

from chematic import rdkit_compat as chem


@pytest.mark.parametrize('writer,supplier,suffix', [
    (chem.SDWriter, chem.SDMolSupplier, '.sdf'),
    (chem.SmilesWriter, chem.SmilesMolSupplier, '.smi'),
    (chem.TDTWriter, chem.TDTMolSupplier, '.tdt'),
])
def test_random_access_matches_stream_and_refreshes_after_replacement(tmp_path, writer, supplier, suffix):
    path = tmp_path / ('molecules' + suffix)

    def write(smiles):
        with writer(str(path)) as out:
            for i, item in enumerate(smiles):
                mol = chem.MolFromSmiles(item)
                mol.SetProp('_Name', f'molecule-{i}')
                out.write(mol)

    def signature(mol):
        return (chem.MolToSmiles(mol), mol.GetProp('_Name')) if mol else None

    write(['CC', 'O', 'c1ccccc1', 'N'])
    data = supplier(str(path))
    expected = list(map(signature, iter(data)))
    assert len(expected) == 4
    assert [signature(data[i]) for i in [3, 0, 2, 2, 1]] == [expected[i] for i in [3, 0, 2, 2, 1]]
    with pytest.raises(IndexError):
        _ = data[-1]
    with pytest.raises(IndexError):
        _ = data[4]
    write(['C', 'CO'])
    assert signature(data[1]) == signature(list(iter(data))[1])
    with pytest.raises(IndexError):
        _ = data[3]


def test_smiles_headers_comments_and_bad_rows(tmp_path):
    path = tmp_path / 'records.smi'
    path.write_text('# comment\nSMILES\tName\tActivity\nCC\tfirst\t3\n\nnot_smiles\tbad\t9\nO\tlast\t4\n')
    data = chem.SmilesMolSupplier(str(path), delimiter='\t')
    assert data[0].GetProp('Activity') == '3'
    assert data[1] is None
    assert data[2].GetProp('Activity') == '4'
    with pytest.raises(IndexError):
        _ = data[3]


def test_tdt_malformed_recovery_matches_stream(tmp_path):
    path = tmp_path / 'records.tdt'
    path.write_text('$SMI<CC>\nNAME<one>\n|\ninvalid\n|\n$SMI<O>\nNAME<two>\n|\n')
    data = chem.TDTMolSupplier(str(path))
    assert [chem.MolToSmiles(m) if m else None for m in (data[i] for i in range(3))] == [
        chem.MolToSmiles(m) if m else None for m in data
    ]


def test_smiles_bad_header_stops_stream(tmp_path):
    path = tmp_path / 'bad.smi'
    path.write_text('"unterminated\nCC first\nO second\n')
    data = chem.SmilesMolSupplier(str(path))
    stream = list(data)
    assert [chem.MolToSmiles(data[i]) if data[i] else None for i in range(len(stream))] == [
        chem.MolToSmiles(mol) if mol else None for mol in stream
    ]
    with pytest.raises(IndexError):
        _ = data[len(stream)]


def test_tdt_invalid_coordinate_mode_is_rejected(tmp_path):
    path = tmp_path / 'empty.tdt'
    path.write_text('')
    data = chem.TDTMolSupplier(str(path), confId2D=0)
    with pytest.raises(NotImplementedError):
        _ = data[0]


@pytest.mark.parametrize('supplier,suffix', [(chem.SDMolSupplier, '.sdf'), (chem.SmilesMolSupplier, '.smi'), (chem.TDTMolSupplier, '.tdt')])
def test_large_index_is_out_of_range(tmp_path, supplier, suffix):
    path = tmp_path / ('empty' + suffix)
    path.write_text('')
    with pytest.raises(IndexError):
        _ = supplier(str(path))[2**100]


def test_sdf_malformed_record_keeps_its_position(tmp_path):
    path = tmp_path / 'bad.sdf'
    with chem.SDWriter(str(path)) as out:
        for smi in ['CC', 'O']:
            out.write(chem.MolFromSmiles(smi))
    first, second = path.read_text(encoding='utf-8').split('$$$$\n', 1)
    path.write_text(first + '$$$$\ninvalid\n$$$$\n' + second, encoding='utf-8')
    supplier = chem.SDMolSupplier(str(path))
    stream = list(iter(supplier))
    assert stream[1] is None
    assert [chem.MolToSmiles(m) if m else None for m in stream] == [
        chem.MolToSmiles(supplier[i]) if supplier[i] else None for i in range(len(stream))
    ]


def test_smiles_csv_quoted_values_and_header(tmp_path):
    path = tmp_path / 'table.csv'
    path.write_text('SMILES,Name,Note\nCC,first,"hello, there"\nO,last,good\n')
    supplier = chem.SmilesMolSupplier(str(path), delimiter=',')
    assert supplier[0].GetProp('Note') == 'hello, there'
    assert supplier[1].GetProp('Note') == 'good'


def test_tdt_name_and_properties(tmp_path):
    path = tmp_path / 'data.tdt'
    path.write_text('$SMI<CC>\nNAME<first>\nACTIVITY<2.3>\n|\n$SMI<O>\nNAME<last>\nACTIVITY<4.5>\n|\n')
    supplier = chem.TDTMolSupplier(str(path))
    for i in range(2):
        a, b = supplier[i], list(iter(supplier))[i]
        assert a.GetProp('_Name') == b.GetProp('_Name')
        assert a.GetProp('ACTIVITY') == b.GetProp('ACTIVITY')


@pytest.mark.parametrize('writer,supplier,suffix', [
    (chem.SDWriter, chem.SDMolSupplier, '.sdf'),
    (chem.SmilesWriter, chem.SmilesMolSupplier, '.smi'),
    (chem.TDTWriter, chem.TDTMolSupplier, '.tdt'),
])
def test_index_accepts_pathlike_and_bytes(tmp_path, writer, supplier, suffix):
    import os
    path = tmp_path / ('分子' + suffix)
    with writer(path) as output:
        output.write(chem.MolFromSmiles('CC'))
    for value in (path, os.fsencode(path)):
        assert chem.MolToSmiles(supplier(value)[0]) == 'CC'
