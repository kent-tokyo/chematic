use chematic_3d::geometry_check::ensemble::{
    EnsembleScreenError, EnsembleScreenLimits, FrameScreenOutcome, FrameScreenStatus,
    screen_ensemble,
};
use chematic_3d::{Coords3D, GeometryCheckConfig, Point3, check_geometry};
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

fn coords(rows: &[[f64; 3]]) -> Coords3D {
    Coords3D {
        points: rows.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect(),
    }
}
fn limits() -> EnsembleScreenLimits {
    EnsembleScreenLimits {
        max_frames: 100,
        max_coordinate_points: 1000,
        max_pairs_per_frame: 1000,
        max_total_pairs: 10000,
    }
}
fn summary(
    outcome: &FrameScreenOutcome,
) -> &chematic_3d::geometry_check::ensemble::FrameScreenSummary {
    match outcome {
        FrameScreenOutcome::Checked { summary, .. } => summary,
        other => panic!("unexpected {other:?}"),
    }
}

#[test]
fn mixed_frames_preserve_order_and_count_every_input() {
    let mol = chematic_smiles::parse("CC").unwrap();
    let good = coords(&[[0.; 3], [1.54, 0., 0.]]);
    let long = coords(&[[0.; 3], [10., 0., 0.]]);
    let bad_count = coords(&[[0.; 3]]);
    let bad_number = coords(&[[0.; 3], [f64::NAN, 0., 0.]]);
    let frames = [good.clone(), long, bad_count, bad_number, good];
    let config = GeometryCheckConfig::default();
    let r = screen_ensemble(&mol, &frames, &config, limits()).unwrap();
    assert_eq!(
        (
            r.frame_count,
            r.passed,
            r.rejected,
            r.inconclusive,
            r.invalid
        ),
        (5, 2, 1, 0, 2)
    );
    assert_eq!(r.estimated_pair_checks, 5);
    assert_eq!(r.config, config);
    for (i, frame) in r.frames.iter().enumerate() {
        match frame {
            FrameScreenOutcome::Checked { index, .. }
            | FrameScreenOutcome::Invalid { index, .. }
            | FrameScreenOutcome::NonFiniteReport { index } => assert_eq!(*index, i),
        }
    }
    assert_eq!(summary(&r.frames[0]).status, FrameScreenStatus::Passed);
    assert_eq!(summary(&r.frames[1]).status, FrameScreenStatus::Rejected);
    assert_eq!(summary(&r.frames[1]).bond_violations, 1);
    assert!(matches!(r.frames[2], FrameScreenOutcome::Invalid { .. }));
    assert!(matches!(r.frames[3], FrameScreenOutcome::Invalid { .. }));
}

#[test]
fn summaries_match_single_frame_geometry() {
    let mol = chematic_smiles::parse("CCC.C").unwrap();
    let frames = [
        coords(&[[0.; 3], [1.54, 0., 0.], [3.08, 0., 0.], [0., 0.5, 0.]]),
        coords(&[[0.; 3], [3., 0., 0.], [4.54, 0., 0.], [30., 0., 0.]]),
    ];
    let config = GeometryCheckConfig::default();
    let batch = screen_ensemble(&mol, &frames, &config, limits()).unwrap();
    for (frame, outcome) in frames.iter().zip(&batch.frames) {
        let one = check_geometry(&mol, frame, &config).unwrap();
        let s = summary(outcome);
        assert_eq!(s.bonds_checked, one.bonds_checked);
        assert_eq!(s.skipped_bonds, one.skipped_bonds.len());
        assert_eq!(s.bond_violations, one.bond_violations.len());
        assert_eq!(s.nonbonded_clashes, one.nonbonded_clashes.len());
        assert_eq!(
            s.max_relative_bond_deviation,
            one.max_relative_bond_deviation
        );
        assert_eq!(s.stereo_declared, one.stereo.n_declared());
        assert_eq!(s.stereo_satisfied, one.stereo.n_satisfied());
        assert_eq!(s.stereo_violations, one.stereo.n_violations());
        assert_eq!(s.stereo_unevaluable, one.stereo.n_unevaluable());
        assert_eq!(
            s.stereo_groups_not_evaluated,
            one.stereo_groups_not_evaluated
        );
    }
}

#[test]
fn unsupported_bonds_are_inconclusive_and_can_coexist_with_violations() {
    let mut b = MoleculeBuilder::new();
    let a = b.add_atom(Atom::new(Element::C));
    let c = b.add_atom(Atom::new(Element::N));
    b.add_atom(Atom::new(Element::O));
    b.add_bond(a, c, BondOrder::Dative).unwrap();
    let mol = b.build();
    let frames = [
        coords(&[[0.; 3], [1.5, 0., 0.], [5., 0., 0.]]),
        coords(&[[0.; 3], [1.5, 0., 0.], [0.1, 0., 0.]]),
    ];
    let r = screen_ensemble(&mol, &frames, &GeometryCheckConfig::default(), limits()).unwrap();
    assert_eq!((r.inconclusive, r.rejected), (1, 1));
    assert_eq!(summary(&r.frames[0]).skipped_bonds, 1);
    assert_eq!(
        summary(&r.frames[0]).status,
        FrameScreenStatus::Inconclusive
    );
    assert_eq!(summary(&r.frames[1]).skipped_bonds, 1);
    assert!(summary(&r.frames[1]).nonbonded_clashes > 0);
}

#[test]
fn pair_and_coordinate_limits_are_inclusive_and_check_actual_input() {
    let mol = chematic_smiles::parse("CC").unwrap();
    let frame = coords(&[[0.; 3], [1.54, 0., 0.]]);
    let frames = [frame.clone(), frame];
    let config = GeometryCheckConfig::default();
    let exact = EnsembleScreenLimits {
        max_frames: 2,
        max_coordinate_points: 4,
        max_pairs_per_frame: 1,
        max_total_pairs: 2,
    };
    assert!(screen_ensemble(&mol, &frames, &config, exact).is_ok());
    for (budget, expected) in [
        (
            EnsembleScreenLimits {
                max_frames: 1,
                ..exact
            },
            "frames",
        ),
        (
            EnsembleScreenLimits {
                max_coordinate_points: 3,
                ..exact
            },
            "coordinate points",
        ),
        (
            EnsembleScreenLimits {
                max_pairs_per_frame: 0,
                ..exact
            },
            "pairs per frame",
        ),
        (
            EnsembleScreenLimits {
                max_total_pairs: 1,
                ..exact
            },
            "total pairs",
        ),
    ] {
        assert!(
            matches!(screen_ensemble(&mol, &frames, &config, budget), Err(EnsembleScreenError::Limit { resource, .. }) if resource == expected)
        );
    }
    let malformed = [coords(&[[0.; 3]; 5])];
    assert!(matches!(
        screen_ensemble(&mol, &malformed, &config, exact),
        Err(EnsembleScreenError::Limit {
            resource: "coordinate points",
            actual: 5,
            ..
        })
    ));
}

#[test]
fn empty_and_invalid_configuration_abort_before_processing() {
    let mol = chematic_smiles::parse("CC").unwrap();
    let frames = [coords(&[[0.; 3], [1.54, 0., 0.]])];
    let default = GeometryCheckConfig::default();
    assert!(matches!(
        screen_ensemble(&mol, &[], &default, limits()),
        Err(EnsembleScreenError::EmptyFrames)
    ));
    for config in [
        GeometryCheckConfig {
            bond_relative_tolerance: f64::NAN,
            ..default
        },
        GeometryCheckConfig {
            bond_relative_tolerance: 1.,
            ..default
        },
        GeometryCheckConfig {
            bond_relative_tolerance: -0.1,
            ..default
        },
        GeometryCheckConfig {
            nonbonded_min_distance: 0.,
            ..default
        },
        GeometryCheckConfig {
            nonbonded_min_distance: f64::INFINITY,
            ..default
        },
    ] {
        assert!(matches!(
            screen_ensemble(&mol, &frames, &config, limits()),
            Err(EnsembleScreenError::Geometry(_))
        ));
    }
    let empty = MoleculeBuilder::new().build();
    assert!(matches!(
        screen_ensemble(&empty, &frames, &default, limits()),
        Err(EnsembleScreenError::Geometry(_))
    ));
}

#[test]
fn planar_declared_stereo_is_not_silently_passed() {
    let mol = chematic_smiles::parse("F[C@](Cl)(Br)I").unwrap();
    let frame = coords(&[
        [1.5, 0., 0.],
        [0.; 3],
        [-1.5, 0., 0.],
        [0., 1.7, 0.],
        [0., -1.9, 0.],
    ]);
    let r = screen_ensemble(&mol, &[frame], &GeometryCheckConfig::default(), limits()).unwrap();
    let s = summary(&r.frames[0]);
    assert_eq!(s.stereo_declared, 1);
    assert_eq!(s.stereo_unevaluable, 1);
    assert_eq!(s.status, FrameScreenStatus::Inconclusive);
}
