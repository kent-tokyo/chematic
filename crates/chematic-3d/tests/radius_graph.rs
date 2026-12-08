use chematic_3d::radius_graph::{RadiusGraphError, RadiusGraphLimits, radius_graph};

fn limits() -> RadiusGraphLimits {
    RadiusGraphLimits {
        max_points: 1000,
        max_candidate_pairs: 1_000_000,
        max_edges: 100_000,
    }
}

#[test]
fn agrees_with_exhaustive_pair_distances_and_direction() {
    let mut points = Vec::new();
    let mut seed = 92u64;
    for _ in 0..180 {
        let mut p = [0.0; 3];
        for x in &mut p {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            *x = ((seed >> 32) as u32 % 2000) as f64 / 100.0 - 10.0;
        }
        points.push(p);
    }
    points.extend([[0., 0., 0.], [0., 0., 0.], [2., 0., 0.]]);
    for cutoff in [0.1, 1.2, 2.0, 5.0] {
        let edges = radius_graph(&points, cutoff, limits()).unwrap();
        let mut expected = Vec::new();
        for (i, a) in points.iter().enumerate() {
            for (j, b) in points.iter().enumerate() {
                if i == j {
                    continue;
                }
                let delta: [f64; 3] = std::array::from_fn(|d| b[d] - a[d]);
                let distance = delta[0].hypot(delta[1]).hypot(delta[2]);
                if distance <= cutoff {
                    expected.push((i, j, delta, distance));
                }
            }
        }
        assert_eq!(edges.len(), expected.len());
        for (edge, (i, j, delta, distance)) in edges.iter().zip(expected) {
            assert_eq!((edge.source, edge.target), (i, j));
            assert_eq!(edge.displacement, delta);
            assert_eq!(edge.distance, distance);
        }
    }
}

#[test]
fn validates_and_fails_without_partial_output() {
    let points = [[0., 0., 0.], [0., 0., 0.], [1., 0., 0.]];
    assert_eq!(
        radius_graph(&points, f64::NAN, limits()),
        Err(RadiusGraphError::InvalidCutoff)
    );
    assert_eq!(
        radius_graph(&[[f64::NAN, 0., 0.]], 1., limits()),
        Err(RadiusGraphError::InvalidCoordinate)
    );
    assert_eq!(
        radius_graph(&[[f64::MAX, 0., 0.]], 1., limits()),
        Err(RadiusGraphError::CoordinateRange)
    );
    assert_eq!(
        radius_graph(
            &points,
            1.,
            RadiusGraphLimits {
                max_points: 2,
                ..limits()
            }
        ),
        Err(RadiusGraphError::PointLimit)
    );
    assert_eq!(
        radius_graph(
            &points,
            1.,
            RadiusGraphLimits {
                max_candidate_pairs: 1,
                ..limits()
            }
        ),
        Err(RadiusGraphError::CandidateLimit)
    );
    assert_eq!(
        radius_graph(
            &points,
            1.,
            RadiusGraphLimits {
                max_edges: 5,
                ..limits()
            }
        ),
        Err(RadiusGraphError::EdgeLimit)
    );
    assert_eq!(radius_graph(&points, 1., limits()).unwrap().len(), 6);
}
