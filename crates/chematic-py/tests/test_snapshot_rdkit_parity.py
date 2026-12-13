"""Cross-check persisted RDKit-compatible search results with RDKit.

The reference comparison is optional when RDKit is not installed.
"""
import chematic
import pytest

Chem = pytest.importorskip("rdkit.Chem")
DataStructs = pytest.importorskip("rdkit.DataStructs")
Generator = pytest.importorskip("rdkit.Chem.rdFingerprintGenerator")


@pytest.mark.parametrize("population_sorted", [False, True])
def test_snapshot_threshold_search_against_rdkit(tmp_path, population_sorted):
    rows = ["invalid[[", "CCO", "C", "CCO", "c1ccccc1", "CCN", "O=C=O", "F[C@H](Cl)Br"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp="rdkit_ecfp4", population_sorted=population_sorted
    )
    path = tmp_path / "index.cidx"
    index.save_snapshot(path)
    restored = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(rows))
    assert restored.failed_indices() == [0]

    generator = Generator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    reference = [(i, generator.GetFingerprint(Chem.MolFromSmiles(s))) for i, s in enumerate(rows) if i]
    for query in ("C", "CCO", "c1ccccc1", "F[C@@H](Cl)Br"):
        query_fp = generator.GetFingerprint(Chem.MolFromSmiles(query))
        scores = [(i, DataStructs.TanimotoSimilarity(query_fp, fp)) for i, fp in reference]
        for threshold in (0.0, 0.5, 0.7, 0.9, 1.0):
            expected = sorted((item for item in scores if item[1] >= threshold), key=lambda item: (-item[1], item[0]))
            actual = restored.search_threshold(query, threshold, k=len(rows))
            assert [i for i, _ in actual] == [i for i, _ in expected]
            assert [score for _, score in actual] == pytest.approx([score for _, score in expected], abs=1e-7)
