use chematic_trajectory::{Error, RmsfAccumulator, aligned_rmsd};

#[test]
fn rigid_alignment_and_rejected_inputs() {
    let reference = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
    let mobile = [[2., 3., 1.], [2., 4., 1.], [1., 3., 1.]];
    assert!(aligned_rmsd(&reference, &mobile, &[0, 1, 2]).unwrap().rmsd < 1e-8);
    assert!(matches!(
        aligned_rmsd(&reference, &mobile[..2], &[0, 1]),
        Err(Error::AtomCountMismatch)
    ));
    assert!(matches!(
        aligned_rmsd(&reference, &mobile, &[0, 0]),
        Err(Error::InvalidSelection)
    ));
    assert!(matches!(
        aligned_rmsd(
            &[[1e308, 0., 0.], [1e308, 0., 0.]],
            &[[0., 0., 0.]; 2],
            &[0, 1]
        ),
        Err(Error::NumericOverflow)
    ));
}

#[test]
fn online_rmsf_and_failed_update_is_atomic() {
    let mut a = RmsfAccumulator::new(2);
    a.push(&[[1., 0., 0.], [0., 0., 0.]]).unwrap();
    assert_eq!(
        a.push(&[[f64::NAN, 0., 0.], [0., 0., 0.]]),
        Err(Error::NonFiniteCoordinate)
    );
    a.push(&[[-1., 0., 0.], [0., 0., 0.]]).unwrap();
    assert_eq!(a.frame_count(), 2);
    assert_eq!(a.rmsf().unwrap(), vec![1., 0.]);
    assert_eq!(
        a.push(&[[1e308, 0., 0.], [0., 0., 0.]]),
        Err(Error::NumericOverflow)
    );
    assert_eq!(a.frame_count(), 2);
    assert_eq!(a.rmsf().unwrap(), vec![1., 0.]);
}

#[test]
fn xyz_stream_keeps_comments_and_rejects_atom_changes() {
    use chematic_trajectory::xyz::{XyzTrajectoryError, XyzTrajectoryReader};
    let text =
        "2\nfirst\nC 0 0 0\nO 1 0 0\n2\nsecond\nC 1 0 0\nO 2 0 0\n2\nthird\nO 2 0 0\nC 1 0 0\n";
    let mut reader =
        XyzTrajectoryReader::new(std::io::Cursor::new(text), false, Default::default());
    assert_eq!(reader.next().unwrap().unwrap().source.comment, "first");
    assert_eq!(
        reader.next().unwrap().unwrap().frame.positions[0],
        [1., 0., 0.]
    );
    assert!(matches!(
        reader.next().unwrap(),
        Err(XyzTrajectoryError::AtomOrderChanged)
    ));
    assert!(reader.next().is_none());
}

#[test]
fn extended_xyz_retains_cell_and_properties() {
    use chematic_trajectory::xyz::XyzTrajectoryReader;
    let text =
        "1\nLattice=\"2 0 0 0 3 0 0 0 4\" Properties=species:S:1:pos:R:3:charge:R:1\nC 0 1 2 0.5\n";
    let mut reader = XyzTrajectoryReader::new(std::io::Cursor::new(text), true, Default::default());
    let frame = reader.next().unwrap().unwrap();
    assert_eq!(
        frame.frame.cell.unwrap(),
        [[2., 0., 0.], [0., 3., 0.], [0., 0., 4.]]
    );
    assert_eq!(frame.source.properties[0].name, "charge");
}

#[test]
fn lammps_orders_atoms_by_id_and_requires_explicit_units() {
    use chematic_trajectory::lammps::LammpsTrajectoryReader;
    let text = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\nITEM: ATOMS id x y z\n2 0.2 0 0\n1 0.1 0 0\nITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\nITEM: ATOMS id x y z\n1 0.3 0 0\n2 0.4 0 0\n";
    let mut reader =
        LammpsTrajectoryReader::new(std::io::Cursor::new(text), Default::default(), 10.).unwrap();
    let first = reader.next().unwrap().unwrap();
    assert_eq!(first.atom_ids, [1, 2]);
    assert_eq!(first.frame.positions, [[1., 0., 0.], [2., 0., 0.]]);
    assert_eq!(first.frame.cell.unwrap()[0], [10., 0., 0.]);
    let second = reader.next().unwrap().unwrap();
    assert_eq!(second.frame.step, Some(1));
    assert!((second.frame.positions[0][0] - 3.).abs() < 1e-12);
    assert!(reader.next().is_none());
    assert!(LammpsTrajectoryReader::new(std::io::Cursor::new(""), Default::default(), 0.).is_err());
}

#[test]
fn md_frame_conversion_does_not_invent_time_or_cell() {
    let source = chematic_3d::MDFrame {
        step: 7,
        coords: chematic_core::Coords3D::new_zeroed(1),
        potential_energy: 0.,
        kinetic_energy: 0.,
        temperature_k: 0.,
    };
    let frame = chematic_trajectory::Frame::try_from(&source).unwrap();
    assert_eq!(frame.positions, [[0., 0., 0.]]);
    assert_eq!(frame.step, Some(7));
    assert!(frame.time_ps.is_none() && frame.cell.is_none());
}

#[test]
fn separate_fit_and_measure_selections() {
    use chematic_trajectory::fitted_selection_rmsd;
    let reference = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let mobile = [[2., 3., 0.], [2., 4., 0.], [1., 3., 0.], [2., 3., 3.]];
    let result = fitted_selection_rmsd(&reference, &mobile, &[0, 1, 2], &[3]).unwrap();
    assert!((result - 2.).abs() < 1e-8);
    assert!(matches!(
        fitted_selection_rmsd(&reference, &mobile, &[0, 1, 2], &[]),
        Err(Error::EmptySelection)
    ));
}

#[test]
fn triclinic_minimum_image_matches_independent_image_enumeration() {
    use chematic_trajectory::periodic::minimum_image;
    let cell = [[4., 0., 0.], [3.7, 1., 0.], [0.2, 0.3, 3.]];
    for x in -4..=4 {
        for y in -4..=4 {
            let point = [x as f64 * 0.47, y as f64 * 0.31, 0.7];
            let got = minimum_image(cell, [0.; 3], point).unwrap();
            let got_sq: f64 = got.iter().map(|v| v * v).sum();
            let mut expected = f64::INFINITY;
            for i in -8..=8 {
                for j in -8..=8 {
                    for k in -2..=2 {
                        let d = [
                            point[0] + i as f64 * 4. + j as f64 * 3.7 + k as f64 * 0.2,
                            point[1] + j as f64 + k as f64 * 0.3,
                            point[2] + k as f64 * 3.,
                        ];
                        expected = expected.min(d.iter().map(|v| v * v).sum());
                    }
                }
            }
            assert!((got_sq - expected).abs() < 1e-10);
        }
    }
    assert!(minimum_image([[0.; 3]; 3], [0.; 3], [1.; 3]).is_err());
    assert!(minimum_image(cell, [0.; 3], [f64::NAN, 0., 0.]).is_err());
}

#[test]
fn unwraps_crossings_and_keeps_state_after_failure() {
    use chematic_trajectory::periodic::{PeriodicError, Unwrapper, wrap};
    let wrapped = wrap(
        [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        [1., 0., 0.],
        [11.5, -0.5, 0.],
    )
    .unwrap();
    assert!((wrapped[0] - 1.5).abs() < 1e-12 && (wrapped[1] - 9.5).abs() < 1e-12);
    let mut u = Unwrapper::new([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]).unwrap();
    assert_eq!(u.push(&[[9.5, 0., 0.]]).unwrap(), [[9.5, 0., 0.]]);
    assert!((u.push(&[[0.5, 0., 0.]]).unwrap()[0][0] - 10.5).abs() < 1e-12);
    assert_eq!(u.push(&[]), Err(PeriodicError::AtomCountMismatch));
    assert_eq!(
        u.push(&[[f64::NAN, 0., 0.]]),
        Err(PeriodicError::NonFiniteCoordinate)
    );
    assert!((u.push(&[[1.5, 0., 0.]]).unwrap()[0][0] - 11.5).abs() < 1e-12);
}

#[test]
fn orthogonal_minimum_image_matches_explicit_enumeration_and_keeps_limits() {
    use chematic_trajectory::periodic::{PeriodicError, minimum_image};
    let cell = [[4.0, 0.0, 0.0], [0.0, -7.0, 0.0], [0.0, 0.0, 10.0]];
    for x in -10..=10 {
        for y in -10..=10 {
            for z in [-5.0, -4.999_999_999_999, 0.1, 4.999_999_999_999, 5.0] {
                let p = [x as f64 * 0.73, y as f64 * 0.61, z];
                let got = minimum_image(cell, [0.0; 3], p).unwrap();
                let got_sq: f64 = got.iter().map(|v| v * v).sum();
                let mut expected = f64::INFINITY;
                for i in -3..=3 {
                    for j in -3..=3 {
                        for k in -2..=2 {
                            let d = [
                                p[0] + 4.0 * i as f64,
                                p[1] - 7.0 * j as f64,
                                p[2] + 10.0 * k as f64,
                            ];
                            expected = expected.min(d.iter().map(|v| v * v).sum());
                        }
                    }
                }
                assert!((got_sq - expected).abs() < 1e-10, "point {p:?}: {got:?}");
            }
        }
    }
    let elongated = [[0.001, 0., 0.], [0., 100., 0.], [0., 0., 1.]];
    assert_eq!(
        minimum_image(elongated, [0.; 3], [0., 40., 0.]),
        Err(PeriodicError::SearchLimit)
    );
}

#[test]
fn analysis_refusals_cover_nonfinite_overflow_and_empty_state() {
    use chematic_trajectory::{Error, RmsfAccumulator, aligned_rmsd, weighted_aligned_rmsd};
    let mut coords = chematic_core::Coords3D::new_zeroed(1);
    coords.points[0].x = f64::NAN;
    let source = chematic_3d::MDFrame {
        step: 0,
        coords,
        potential_energy: 0.,
        kinetic_energy: 0.,
        temperature_k: 0.,
    };
    assert_eq!(
        chematic_trajectory::Frame::try_from(&source).unwrap_err(),
        Error::NonFiniteCoordinate
    );
    let good = [[0., 0., 0.], [1., 0., 0.]];
    let bad = [[0., 0., 0.], [f64::INFINITY, 0., 0.]];
    assert_eq!(
        aligned_rmsd(&good, &bad, &[0]).unwrap_err(),
        Error::NonFiniteCoordinate
    );
    // A positive weight that underflows during normalisation.
    assert_eq!(
        weighted_aligned_rmsd(&good, &good, &[0, 1], &[f64::MAX, 1e-300]).unwrap_err(),
        Error::NumericOverflow
    );
    let acc = RmsfAccumulator::new(2);
    assert_eq!(acc.mean_positions().unwrap_err(), Error::NoFrames);
    let mut acc = RmsfAccumulator::new(1);
    acc.push(&[[f64::MAX, 0., 0.]]).unwrap();
    assert_eq!(
        acc.push(&[[-f64::MAX, 0., 0.]]).unwrap_err(),
        Error::NumericOverflow
    );
}

#[test]
fn lammps_and_xyz_refusals() {
    use chematic_trajectory::lammps::{LammpsTrajectoryError, LammpsTrajectoryReader};
    use chematic_trajectory::xyz::XyzTrajectoryReader;
    let frame = |step: u32, ids: [&str; 2], x: &str| {
        format!(
            "ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\nITEM: ATOMS id x y z\n{} {x} 0 0\n{} 0.1 0 0\n",
            ids[0], ids[1]
        )
    };
    let first = |text: String, scale: f64| {
        LammpsTrajectoryReader::new(std::io::Cursor::new(text), Default::default(), scale)
            .unwrap()
            .next()
            .unwrap()
    };
    assert!(matches!(
        first(frame(0, ["0", "1"], "0"), 1.),
        Err(LammpsTrajectoryError::InvalidId)
    ));
    assert!(matches!(
        first(frame(0, ["1", "1"], "0"), 1.),
        Err(LammpsTrajectoryError::InvalidId)
    ));
    assert!(matches!(
        first(frame(0, ["1", "2"], "1e300"), 1e10),
        Err(LammpsTrajectoryError::NonFiniteCoordinate)
    ));
    assert!(matches!(
        first("ITEM: TIMESTEP\nx\n".into(), 1.),
        Err(LammpsTrajectoryError::Parse(_))
    ));
    let changed = frame(0, ["1", "2"], "0") + &frame(1, ["1", "3"], "0");
    let mut reader =
        LammpsTrajectoryReader::new(std::io::Cursor::new(changed), Default::default(), 1.).unwrap();
    assert!(reader.next().unwrap().is_ok());
    assert!(matches!(
        reader.next().unwrap(),
        Err(LammpsTrajectoryError::AtomIdsChanged)
    ));
    assert!(reader.next().is_none());
    let mut xyz = XyzTrajectoryReader::new(
        std::io::Cursor::new("2\nc\nC 0 0\n"),
        false,
        Default::default(),
    );
    assert!(xyz.next().unwrap().is_err());
    assert!(xyz.next().is_none());
    let lattice =
        "1\nLattice=\"1e308 0 0 0 1e308 0 0 0 1e400\" Properties=species:S:1:pos:R:3\nC 0 1 2\n";
    let mut ext = XyzTrajectoryReader::new(std::io::Cursor::new(lattice), true, Default::default());
    assert!(ext.next().unwrap().is_err());
}
