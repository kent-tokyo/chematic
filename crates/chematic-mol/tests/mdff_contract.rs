use chematic_mol::{MdffAtom, MdffRecord, parse_mdff, write_mdff};

#[test]
fn mdff_preserves_skew_cell_and_species_order() {
    let source = "3\nskew\n4.1 0 0\n1.2 5.3 0\n0.4 0.8 6.7\n2\nSi O\n1 2\nFractional\nSi 0.1 0.2 0.3\nO 0.4 0.5 0.6\nO 0.7 0.8 0.9\n";
    let record = parse_mdff(source).unwrap();
    assert_eq!(
        record.cell,
        [[4.1, 0., 0.], [1.2, 5.3, 0.], [0.4, 0.8, 6.7]]
    );
    assert_eq!(record.types, [14, 8]);
    assert_eq!(
        record
            .atoms
            .iter()
            .map(|a| a.type_index)
            .collect::<Vec<_>>(),
        [0, 1, 1]
    );
    assert_eq!(record.atoms[2].position, [0.7, 0.8, 0.9]);
    assert!(record.fractional);
    assert_eq!(parse_mdff(&write_mdff(&record).unwrap()).unwrap(), record);
    let fixed = include_str!("data/mdff-chematic-skew-fractional.posff");
    let normalized = write_mdff(&record)
        .unwrap()
        .lines()
        .map(str::trim_end)
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    assert_eq!(normalized, fixed);

    // Open Babel 3.2.1 read the named POSFF, with bonding disabled. Compare
    // independently calculated Cartesian coordinates and cell parameters at
    // the external XYZ/CIF writers' displayed precision.
    let external =
        chematic_mol::parse_xyz(include_str!("data/mdff-openbabel-skew-fractional.xyz")).unwrap();
    for (i, atom) in external.atoms.iter().enumerate() {
        assert_eq!(atom.element.atomic_number(), [14, 8, 8][i]);
        for (axis, value) in [atom.x, atom.y, atom.z].into_iter().enumerate() {
            let expected: f64 = (0..3)
                .map(|v| record.atoms[i].position[v] * record.cell[v][axis])
                .sum();
            assert!((value - expected).abs() < 1e-5);
        }
    }
    assert_eq!(external.atoms.len(), 3);
    let cif =
        chematic_mol::parse_cif(include_str!("data/mdff-openbabel-skew-fractional.cif")).unwrap();
    let cell = cif.cell.unwrap();
    let dot = |x: [f64; 3], y: [f64; 3]| -> f64 { (0..3).map(|i| x[i] * y[i]).sum() };
    let length = |x| dot(x, x).sqrt();
    let angle = |x, y| (dot(x, y) / (length(x) * length(y))).acos().to_degrees();
    let [a, b, c] = record.cell;
    for (actual, expected) in [
        (cell.a, length(a)),
        (cell.b, length(b)),
        (cell.c, length(c)),
        (cell.alpha, angle(b, c)),
        (cell.beta, angle(a, c)),
        (cell.gamma, angle(a, b)),
    ] {
        assert!((actual - expected).abs() < 0.00006);
    }
}

#[test]
fn mdff_round_trip_cartesian_and_fractional() {
    let record = MdffRecord {
        title: "water".into(),
        cell: [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        types: vec![8, 1, 8],
        fractional: false,
        masses: None,
        charges: None,
        atoms: vec![
            MdffAtom {
                type_index: 0,
                position: [0., 0., 0.],
            },
            MdffAtom {
                type_index: 1,
                position: [1., 0., 0.],
            },
            MdffAtom {
                type_index: 2,
                position: [2., 0., 0.],
            },
        ],
    };
    let text = write_mdff(&record).unwrap();
    assert_eq!(parse_mdff(&text).unwrap(), record, "{}", text);
    let mut fractional = record.clone();
    fractional.fractional = true;
    assert_eq!(
        parse_mdff(&write_mdff(&fractional).unwrap()).unwrap(),
        fractional
    );
    assert!(parse_mdff(&text.replace("Cartesian", "Unknown")).is_err());
    let mut interleaved = record;
    interleaved.atoms.swap(0, 1);
    assert!(write_mdff(&interleaved).is_err());
}

#[test]
fn mdff_companion_preserves_type_charges_and_rejects_ambiguous_output() {
    let record = MdffRecord {
        title: "water".into(),
        cell: [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        types: vec![8, 1],
        fractional: false,
        atoms: vec![
            MdffAtom {
                type_index: 0,
                position: [0., 0., 0.],
            },
            MdffAtom {
                type_index: 1,
                position: [1., 0., 0.],
            },
        ],
        charges: Some(vec![-0.8, 0.4]),
        masses: Some(vec![15.999, 1.008]),
    };
    assert!(write_mdff(&record).is_err());
    let (text, ions) = chematic_mol::write_mdff_with_ions(&record).unwrap();
    let parsed = chematic_mol::parse_mdff_with_ions(&text, ions.as_deref()).unwrap();
    assert_eq!(parsed, record);
    assert!(chematic_mol::parse_mdff_with_ions(&text, Some("! O H\nqch = 0\n")).is_err());
    assert!(chematic_mol::parse_mdff_with_ions(&text, Some("! O H\nqch = NaN 0.4\n")).is_err());
}

#[test]
fn reads_open_babel_321_cartesian_mdff_fixture() {
    // Open Babel 3.2.1: obabel -ixyz -omdff, water in angstroms.
    let source = "3\nwater\n0.0  0.0  0.0\n0.0  0.0  0.0\n0.0  0.0  0.0\n2\nO   H\n1   2\nCartesian\nO        0.0000000000000000000      0.0000000000000000000      0.0000000000000000000\nH        0.9599999999999999645      0.0000000000000000000      0.0000000000000000000\nH       -0.2399999999999999911      0.9300000000000000488      0.0000000000000000000\n";
    let record = parse_mdff(source).unwrap();
    assert_eq!(record.title, "water");
    assert_eq!(record.types, vec![8, 1]);
    assert_eq!(record.cell, [[0.0; 3]; 3]);
    assert!(!record.fractional);
    assert_eq!(record.atoms[0].type_index, 0);
    assert_eq!(record.atoms[1].type_index, 1);
    assert_eq!(record.atoms[2].type_index, 1);
    assert_eq!(record.atoms[1].position, [0.96, 0.0, 0.0]);
    assert_eq!(record.atoms[2].position, [-0.24, 0.93, 0.0]);
    assert_eq!(parse_mdff(&write_mdff(&record).unwrap()).unwrap(), record);
    // Open Babel 3.2.1 companion produced with -xi for the same water input.
    let ions = " ! O  H  \n mass = 15.9994d0 1.00794d0 \n ! O  H  \n qch = 0d0 0d0 \n";
    let with_ions = chematic_mol::parse_mdff_with_ions(source, Some(ions)).unwrap();
    assert_eq!(with_ions.masses, Some(vec![15.9994, 1.00794]));
    assert_eq!(with_ions.charges, Some(vec![0.0, 0.0]));
    let (written, companion) = chematic_mol::write_mdff_with_ions(&with_ions).unwrap();
    assert_eq!(
        chematic_mol::parse_mdff_with_ions(&written, companion.as_deref()).unwrap(),
        with_ions
    );
}

#[test]
fn mdff_reads_fortran_cell_values_and_coordinate_mode_aliases() {
    let input = "1\ntest\n1D1 0d0 0\n0 1d1 0\n0 0 1D1\n1\nH\n1\nCartesian\nH 0.2D0 0.3d0 0.4\n";
    for mode in ["Cartesian", "CARTESIAN", "C", "k"] {
        let record = parse_mdff(&input.replace("Cartesian", mode)).unwrap();
        assert!(!record.fractional);
        assert_eq!(record.cell, [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]);
        assert_eq!(record.atoms[0].position, [0.2, 0.3, 0.4]);
    }
    for mode in ["Fractional", "FRACTIONAL", "Direct", ""] {
        let record = parse_mdff(&input.replace("Cartesian", mode)).unwrap();
        assert!(record.fractional);
        assert_eq!(record.atoms[0].position, [0.2, 0.3, 0.4]);
        assert_eq!(parse_mdff(&write_mdff(&record).unwrap()).unwrap(), record);
    }
    assert!(parse_mdff(&input.replace("1D1", "NaN")).is_err());
    assert!(parse_mdff(&input.replace("Cartesian", "Unknown")).is_err());
}

#[test]
fn open_babel_reads_chematic_cartesian_and_fractional_water() {
    let expected = [[0., 0., 0.], [0.96, 0., 0.], [-0.24, 0.93, 0.]];
    for (fractional, source, xyz) in [
        (
            false,
            include_str!("data/mdff-chematic-water-cartesian.posff"),
            include_str!("data/mdff-openbabel-water-cartesian.xyz"),
        ),
        (
            true,
            include_str!("data/mdff-chematic-water-fractional.posff"),
            include_str!("data/mdff-openbabel-water-fractional.xyz"),
        ),
    ] {
        let record = parse_mdff(source).unwrap();
        assert_eq!(record.fractional, fractional);
        assert_eq!(record.cell, [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]);
        assert_eq!(write_mdff(&record).unwrap(), source);
        let external = chematic_mol::parse_xyz(xyz).unwrap();
        assert_eq!(external.atoms.len(), 3);
        for ((atom, position), number) in external.atoms.iter().zip(expected).zip([8, 1, 1]) {
            assert_eq!(atom.element.atomic_number(), number);
            assert_eq!([atom.x, atom.y, atom.z], position);
        }
    }
}

#[test]
fn open_babel_ions_probe_exposes_formal_charge_conversion() {
    // These SDF outputs came from Open Babel 3.2.1 reading the fixed POSFF
    // with qch-only IONS.POT and no terminal newline. Fractional per-type
    // values are not preserved as formal charges by that external converter.
    let (fractional, _) =
        chematic_mol::parse_mol(include_str!("data/mdff-openbabel-ions-fractional.sdf")).unwrap();
    assert_eq!(
        fractional
            .atoms()
            .map(|(_, a)| a.charge)
            .collect::<Vec<_>>(),
        [0, 0, 0]
    );
    let (integer, _) =
        chematic_mol::parse_mol(include_str!("data/mdff-openbabel-ions-integer.sdf")).unwrap();
    assert_eq!(
        integer.atoms().map(|(_, a)| a.charge).collect::<Vec<_>>(),
        [-1, 1, 1]
    );
    let source = include_str!("data/mdff-chematic-water-cartesian.posff");
    let ions = include_str!("data/mdff-chematic-water-ions.pot");
    let record = chematic_mol::parse_mdff_with_ions(source, Some(ions)).unwrap();
    assert_eq!(record.charges.unwrap(), [-0.8, 0.4]);
    assert_eq!(record.masses.unwrap(), [15.9994, 1.00794]);
}

#[test]
fn mdff_unlabeled_ions_use_declared_posff_type_order() {
    let source = include_str!("data/mdff-chematic-water-cartesian.posff");
    let record = chematic_mol::parse_mdff_with_ions(source, Some("qch = -0.8d0 0.4d0")).unwrap();
    assert_eq!(record.types, [8, 1]);
    assert_eq!(record.charges.as_deref(), Some(&[-0.8, 0.4][..]));
    assert!(record.masses.is_none());
    let (geometry, ions) = chematic_mol::write_mdff_with_ions(&record).unwrap();
    assert_eq!(
        chematic_mol::parse_mdff_with_ions(&geometry, ions.as_deref()).unwrap(),
        record
    );
    assert!(chematic_mol::parse_mdff_with_ions(source, Some("qch = -0.8d0")).is_err());
    assert!(chematic_mol::parse_mdff_with_ions(source, Some("")).is_err());
    assert!(chematic_mol::parse_mdff_with_ions(source, Some("! O H\n")).is_ok());
    assert!(chematic_mol::parse_mdff_with_ions(source, Some("! H O\nqch = -0.8d0 0.4d0")).is_err());
}
