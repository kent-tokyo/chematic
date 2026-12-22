"""Parallel bulk identifiers and SDF reading equal the per-row paths."""
import gzip

import pytest

import chematic

SMILES = [
    "c1ccccc1",
    "CCO",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "C[C@H](N)C(=O)O",
    "F/C=C/F",
    "NOT_VALID???",
    "c1ccc2[nH]ccc2c1",
    "[Na+].[Cl-]",
]


def _per_row(getter):
    out = []
    for text in SMILES:
        try:
            mol = chematic.from_smiles(text)
        except Exception:
            out.append(None)
            continue
        try:
            out.append(getter(mol))
        except ValueError:
            out.append(None)
    return out


@pytest.mark.parametrize(
    ("name", "getter"),
    [
        ("canonical_smiles", lambda m: m.smiles),
        ("rdkit_smiles", lambda m: m.rdkit_smiles),
        ("approximate_inchi", lambda m: m.approximate_inchi),
        ("approximate_inchikey", lambda m: m.approximate_inchikey),
    ],
)
@pytest.mark.parametrize("n_threads", [None, 1, 2])
def test_bulk_identifiers_match_per_row(name, getter, n_threads):
    rows = getattr(chematic.bulk, name)(SMILES, n_threads=n_threads)
    assert rows == _per_row(getter)
    assert rows[SMILES.index("NOT_VALID???")] is None


def _sdf_text():
    parts = []
    for i, text in enumerate(SMILES):
        if text == "NOT_VALID???":
            parts.append("garbage\nnot a mol\n$$$$\n")
            continue
        block = chematic.from_smiles(text).to_mol_block().rstrip("\n")
        parts.append(f"{block}\n>  <ID>\n{i}\n\n$$$$\n")
        parts.append("\n$$$$\n")
    return "".join(parts * 3)


def _key(item):
    index, record, error = item
    if record is None:
        return (index, None, error)
    return (index, record.smiles, record.name, record.properties(), error)


@pytest.mark.parametrize(
    "kwargs",
    [{}, {"max_records": 7}, {"max_input_bytes": 2000}, {"max_record_bytes": 300}],
)
@pytest.mark.parametrize("n_threads", [None, 1, 2])
def test_bulk_read_sdf_matches_iter_sdf_checked(tmp_path, kwargs, n_threads):
    path = tmp_path / "mols.sdf"
    path.write_text(_sdf_text())
    expected = [_key(x) for x in chematic.iter_sdf_checked(path, **kwargs)]
    got = [_key(x) for x in chematic.bulk.read_sdf(path, n_threads=n_threads, **kwargs)]
    assert got == expected
    assert any(x[1] is None for x in expected)


def test_bulk_read_sdf_gzip_auto(tmp_path):
    path = tmp_path / "mols.sdf.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(_sdf_text())
    expected = [_key(x) for x in chematic.iter_sdf_checked(path, compression="auto")]
    got = [_key(x) for x in chematic.bulk.read_sdf(path, compression="auto", n_threads=2)]
    assert got == expected


def test_bulk_read_sdf_rejects_bad_arguments(tmp_path):
    path = tmp_path / "mols.sdf"
    path.write_text(_sdf_text())
    with pytest.raises(ValueError):
        chematic.bulk.read_sdf(path, compression="zip")
    with pytest.raises(ValueError):
        chematic.bulk.read_sdf(path, max_records=0)
    with pytest.raises(OSError):
        chematic.bulk.read_sdf(tmp_path / "missing.sdf")


@pytest.mark.parametrize("n_threads", [None, 1, 2])
@pytest.mark.parametrize("kwargs", [{}, {"max_records": 7}, {"max_record_bytes": 300}])
def test_bulk_iter_sdf_preserves_checked_records_and_boundaries(tmp_path, kwargs, n_threads):
    path = tmp_path / "mols.sdf"
    path.write_text(_sdf_text())
    expected = [_key(x) for x in chematic.iter_sdf_checked(path, **kwargs)]
    batches = list(chematic.bulk.iter_sdf(path, batch_size=3, max_batch_bytes=400,
                                         n_threads=n_threads, **kwargs))
    assert batches and all(0 < len(batch) <= 3 for batch in batches)
    assert [_key(item) for batch in batches for item in batch] == expected
    if len(expected) > 3:
        assert len(batches) > 1


def test_bulk_iter_sdf_gzip_and_invalid_limits(tmp_path):
    path = tmp_path / "mols.sdf.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(_sdf_text())
    expected = [_key(x) for x in chematic.iter_sdf_checked(path, compression="auto")]
    got = [_key(item) for batch in chematic.bulk.iter_sdf(path, compression="auto", n_threads=2)
           for item in batch]
    assert got == expected
    for kwargs in ({"batch_size": 0}, {"batch_size": 4097}, {"max_batch_bytes": 0},
                   {"compression": "zip"}, {"max_records": 0}):
        with pytest.raises(ValueError):
            chematic.bulk.iter_sdf(path, **kwargs)


def test_bulk_iter_sdf_can_close_early(tmp_path):
    path = tmp_path / "mols.sdf"
    path.write_text(_sdf_text())
    stream = chematic.bulk.iter_sdf(path, batch_size=1, max_batch_bytes=1)
    assert not stream.closed
    assert len(next(stream)) == 1
    stream.close()
    stream.close()
    assert stream.closed
    assert list(stream) == []

    stream = chematic.bulk.iter_sdf(path, batch_size=2)
    list(stream)
    assert stream.closed


@pytest.mark.parametrize("compression", ["plain", "gzip"])
def test_bulk_iter_sdf_context_closes_on_early_exit_and_exception(tmp_path, compression):
    path = tmp_path / "mols.sdf"
    if compression == "gzip":
        path.write_bytes(gzip.compress(_sdf_text().encode()))
    else:
        path.write_text(_sdf_text(), encoding="utf-8")
    stream = chematic.bulk.iter_sdf(path, compression=compression, batch_size=1,
                                    max_batch_bytes=1, n_threads=2)
    with pytest.raises(RuntimeError, match="stop"):
        with stream as active:
            assert active is stream
            assert len(next(active)) == 1
            raise RuntimeError("stop")
    assert stream.closed
    assert list(stream) == []
    stream.close()
    with chematic.bulk.iter_sdf(path, compression=compression, batch_size=1) as normal:
        assert len(next(normal)) == 1
    assert normal.closed
    assert list(normal) == []


def test_bulk_iter_sdf_reports_truncated_gzip_trailer(tmp_path):
    path = tmp_path / "truncated.sdf.gz"
    data = gzip.compress(_sdf_text().encode())
    path.write_bytes(data[:-4])
    expected = [_key(x) for x in chematic.iter_sdf_checked(path, compression="gzip")]
    got = [_key(item) for batch in chematic.bulk.iter_sdf(path, compression="gzip", batch_size=2)
           for item in batch]
    assert got == expected
    assert expected[-1][2] is not None
