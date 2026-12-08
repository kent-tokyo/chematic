import math
import pytest
import chematic


def test_streaming_rdf_periodic_counts_normalization_and_atomic_failure():
    acc = chematic.TrajectoryRdf(3, [0, 1], [0, 1, 2], 4., 4, max_pairs_per_frame=10)
    with pytest.raises(ValueError):
        acc.result()
    for side in (10., 12.):
        cell = [[side, 0., 0.], [0., side, 0.], [0., 0., side]]
        acc.push([(0., 0., 0.), (side - 0.5, 0., 0.), (2., 0., 0.)], cell)
    with pytest.raises(ValueError):
        acc.push([(0., 0., 0.), (5.5, 0., 0.), (2., 0., 0.)], [[6., 0., 0.], [0., 6., 0.], [0., 0., 6.]])
    result = acc.result()
    assert result["frame_count"] == 2
    assert result["bin_edges"] == [0., 1., 2., 3., 4.]
    assert result["counts"] == [4, 0, 4, 0]
    assert result["coordination"] == [1., 1., 2., 2.]
    expected = 4. / ((4. / 3.) * math.pi * (4. / 1000. + 4. / 1728.))
    assert result["rdf"][0] == pytest.approx(expected)
