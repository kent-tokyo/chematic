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
        ("inchi", lambda m: m.inchi),
        ("inchikey", lambda m: m.inchikey),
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
