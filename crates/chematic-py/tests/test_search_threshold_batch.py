import math
import pytest
import chematic


@pytest.mark.parametrize('sorted_index', [False, True])
def test_batch_matches_individual_and_original_ids(sorted_index):
    index = chematic.PreparedFingerprintIndex.from_smiles(['CCO', 'not smiles', 'C', 'CCO', 'N'], population_sorted=sorted_index)
    queries = [('CCO', 1., 5), ('N', 0., 3), ('C', 0.7, 0)]
    assert index.failed_indices() == [1]
    assert index.search_threshold_batch(queries) == [index.search_threshold(*query) for query in queries]
    assert [i for i, _ in index.search_threshold_batch(queries)[0]] == [0, 3]


def test_batch_rejects_invalid_inputs_and_preserves_existing_index():
    index = chematic.PreparedFingerprintIndex.from_smiles(['C', 'CC'])
    before = index.search_threshold('C', 0., 10)
    invalid = [[], [('C', math.nan, 1)], [('C', -0.1, 1)], [('C', 1.1, 1)], [('C', 0.1, 1), ('bad smiles', 0.1, 1)]]
    for queries in invalid:
        with pytest.raises(ValueError):
            index.search_threshold_batch(queries)
        assert index.search_threshold('C', 0., 10) == before
    with pytest.raises(ValueError):
        index.search_threshold_batch([('C', 0.1, 2)], max_results_per_query=1)
    with pytest.raises(ValueError):
        index.search_threshold_batch([('C', 0.1, 2), ('C', 0.1, 2)], max_total_results=3)
    with pytest.raises(ValueError):
        index.search_threshold_batch([('C', 0.1, 1), ('C', 0.1, 1)], max_queries=1)


@pytest.mark.parametrize('profile', ['ecfp4', 'ecfp6', 'ecfp4_chiral', 'fcfp4', 'maccs', 'topo_path', 'rdkit_ecfp4'])
def test_batch_supports_all_profiles(profile):
    index = chematic.PreparedFingerprintIndex.from_smiles(['CCO', 'C', 'CCN'], fp=profile)
    queries = [('CCO', 0.0, 3), ('N', 0.7, 2)]
    assert index.search_threshold_batch(queries) == [index.search_threshold(*query) for query in queries]


def test_parallel_queries_preserve_order_and_errors():
    index = chematic.PreparedFingerprintIndex.from_smiles(['CCO', 'C', 'CCN', 'CCO'])
    queries = [('CCO', 1., 10), ('N', 0., 3), ('C', 0.7, 1)]
    assert index.search_threshold_batch(queries, threads=2) == index.search_threshold_batch(queries, threads=1)
    with pytest.raises(ValueError, match='query 1'):
        index.search_threshold_batch([('C', 0.5, 1), ('bad smiles', 0.5, 1), ('also bad', 0.5, 1)], threads=2)
    for threads in (0, 65):
        with pytest.raises(ValueError, match='threads'):
            index.search_threshold_batch(queries, threads=threads)
