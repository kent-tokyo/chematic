import random

import chematic
import pytest


def test_rdkit_default_ordering():
    edges = {(0, 3), (0, 5), (1, 3), (1, 4), (2, 4)}
    distances = [0.0 if (j, i) in edges else 1.0 for i in range(6) for j in range(i)]
    assert chematic.butina_cluster_distances(distances, 6, 0.5) == [[4, 1, 2], [3, 0], [5]]
    Butina = pytest.importorskip("rdkit.ML.Cluster.Butina")
    assert Butina.ClusterData(distances, 6, 0.5, isDistData=True, reordering=True) == ((4, 1, 2), (0, 3, 5))


def test_existing_smiles_api():
    assert chematic.butina_cluster(["C", "C", "invalid"], 0.65) == [[1, 0]]


def test_invalid_distances():
    for distances, n, cutoff in [([1.0], 3, 0.5), ([float('nan')], 2, 0.5), ([], 0, -1.0)]:
        with pytest.raises(ValueError):
            chematic.butina_cluster_distances(distances, n, cutoff)


def test_against_rdkit():
    pytest.importorskip('rdkit')
    from rdkit.ML.Cluster import Butina
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem

    rng = random.Random(472)
    cases = [([], 0, 0.5), ([], 1, 0.5)]
    for case in range(18):
        n = 2 + case % 9
        cases.append(([rng.choice([0.0, 0.5, 1.0]) for _ in range(n * (n - 1) // 2)], n, 0.5))
    mols = [Chem.MolFromSmiles(s) for s in ['CCO', 'CCN', 'CCC', 'c1ccccc1', 'c1ccncc1', 'CC(=O)O']]
    fps = [AllChem.GetMorganFingerprintAsBitVect(m, 2) for m in mols]
    cases.append(([1 - DataStructs.TanimotoSimilarity(fps[i], fps[j]) for i in range(len(fps)) for j in range(i)], len(fps), 0.6))
    assert len(cases) == 21
    for distances, n, cutoff in cases:
        expected = Butina.ClusterData(distances, n, cutoff, isDistData=True)
        assert chematic.butina_cluster_distances(distances, n, cutoff) == [list(c) for c in expected]
