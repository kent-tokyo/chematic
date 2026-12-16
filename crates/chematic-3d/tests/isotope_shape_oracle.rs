use chematic_3d::{pmi, radius_of_gyration, rdkit_pmi2, rdkit_radius_of_gyration};
use chematic_core::{Atom, AtomIdx, Coords3D, Element, Molecule, MoleculeBuilder, Point3};

type DescriptorFn = fn(
    &Molecule,
    &Coords3D,
) -> Result<
    chematic_3d::rdkit_shape_descriptors::DescriptorValue,
    chematic_3d::rdkit_shape_descriptors::RdkitDescriptorError,
>;

fn pair(atomic_number: u8, isotope: Option<u16>) -> (Molecule, Coords3D) {
    let mut builder = MoleculeBuilder::new();
    let mut atom = Atom::new(Element::from_atomic_number(atomic_number).unwrap());
    atom.isotope = isotope;
    builder.add_atom(atom);
    builder.add_atom(Atom::new(Element::C));
    let mol = builder.build();
    let mut coords = Coords3D::new_zeroed(2);
    coords.set(AtomIdx(1), Point3::new(1., 0., 0.));
    (mol, coords)
}

#[test]
fn isotope_weighted_shape_matches_independent_rdkit_oracle() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/rdkit_isotope_shape_2025_09_3.json")).unwrap();
    assert_eq!(fixture["rdkit"], "2025.09.3");
    let cases = fixture["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 20);
    for row in cases {
        let z = row["atomic_number"].as_u64().unwrap() as u8;
        let isotope = row["isotope"].as_u64().unwrap() as u16;
        let expected_pmi = row["pmi2"].as_f64().unwrap();
        let expected_radius = row["radius"].as_f64().unwrap();
        let (mol, coords) = pair(z, Some(isotope));
        for value in [
            pmi(&mol, &coords).1,
            rdkit_pmi2(&mol, &coords).unwrap().value,
        ] {
            assert!(
                (value - expected_pmi).abs() < 1e-8,
                "Z={z}, isotope={isotope}: {value} vs {expected_pmi}"
            );
        }
        for value in [
            radius_of_gyration(&mol, &coords),
            rdkit_radius_of_gyration(&mol, &coords).unwrap().value,
        ] {
            assert!(
                (value - expected_radius).abs() < 1e-8,
                "Z={z}, isotope={isotope}: {value} vs {expected_radius}"
            );
        }
    }
}

#[test]
fn native_shape_uses_average_atomic_weights_for_twenty_elements() {
    // Analytic result for two atoms 1 A apart: PMI = m1*m2/(m1+m2),
    // Rg = sqrt(m1*m2)/(m1+m2). Carbon's average mass is 12.011 Da.
    let cases = [
        (3, 6.941),
        (4, 9.012),
        (5, 10.811),
        (10, 20.180),
        (11, 22.990),
        (12, 24.305),
        (13, 26.982),
        (14, 28.086),
        (18, 39.948),
        (19, 39.098),
        (20, 40.078),
        (21, 44.956),
        (22, 47.867),
        (23, 50.944),
        (24, 51.996),
        (25, 54.938),
        (26, 55.845),
        (27, 58.933),
        (28, 58.693),
        (29, 63.546),
    ];
    for (z, mass) in cases {
        let (mol, coords) = pair(z, None);
        let expected_pmi = mass * 12.011 / (mass + 12.011);
        let expected_radius = (mass * 12.011_f64).sqrt() / (mass + 12.011);
        assert!((pmi(&mol, &coords).1 - expected_pmi).abs() < 1e-9, "Z={z}");
        assert!(
            (radius_of_gyration(&mol, &coords) - expected_radius).abs() < 1e-9,
            "Z={z}"
        );
    }
}

fn six_axis_points(scale: f64) -> (Molecule, Coords3D) {
    let mut builder = MoleculeBuilder::new();
    for _ in 0..6 {
        builder.add_atom(Atom::new(Element::C));
    }
    let mut coords = Coords3D::new_zeroed(6);
    for (i, [x, y, z]) in [
        [1., 0., 0.],
        [-1., 0., 0.],
        [0., 2., 0.],
        [0., -2., 0.],
        [0., 0., 3.],
        [0., 0., -3.],
    ]
    .into_iter()
    .enumerate()
    {
        coords.set(
            AtomIdx(i as u32),
            Point3::new(x * scale, y * scale, z * scale),
        );
    }
    (builder.build(), coords)
}

#[test]
fn dimensionless_shape_and_inertial_factor_remain_valid_at_large_scales() {
    use chematic_3d::{rdkit_asphericity, rdkit_eccentricity, rdkit_inertial_shape_factor};
    let (mol, ordinary) = six_axis_points(1.0);
    let (_, large) = six_axis_points(1e100);
    let reference = rdkit_asphericity(&mol, &ordinary).unwrap().value;
    let actual = rdkit_asphericity(&mol, &large).unwrap().value;
    assert!((actual - reference).abs() < 1e-12);
    let reference = rdkit_eccentricity(&mol, &ordinary).unwrap().value;
    let actual = rdkit_eccentricity(&mol, &large).unwrap().value;
    assert!((actual - reference).abs() < 1e-12);
    let reference = rdkit_inertial_shape_factor(&mol, &ordinary).unwrap().value;
    let actual = rdkit_inertial_shape_factor(&mol, &large).unwrap().value;
    assert!(actual > 0.0);
    assert!((actual * 1e200 - reference).abs() < 1e-12);
}

#[test]
fn all_checked_shape_descriptors_reject_overflowed_tensors() {
    use chematic_3d::rdkit_shape_descriptors::*;
    let (mol, coords) = six_axis_points(1e200);
    let functions: [DescriptorFn; 11] = [
        rdkit_pmi1,
        rdkit_pmi2,
        rdkit_pmi3,
        rdkit_npr1,
        rdkit_npr2,
        rdkit_radius_of_gyration,
        rdkit_inertial_shape_factor,
        rdkit_eccentricity,
        rdkit_asphericity,
        rdkit_spherocity_index,
        rdkit_pbf,
    ];
    for function in functions {
        assert!(matches!(
            function(&mol, &coords),
            Err(RdkitDescriptorError::DegenerateGeometry {
                reason: "non-finite intermediate in coordinate calculation"
            })
        ));
    }
}

#[test]
fn zero_and_unknown_isotope_labels_follow_rdkit_mass_fallback() {
    for (isotope, expected_pmi, expected_radius) in [
        (0, 6.0055, 0.5),
        (999, 11.868307070842949, 0.10834688924382417),
    ] {
        let (mol, coords) = pair(6, Some(isotope));
        assert!((rdkit_pmi2(&mol, &coords).unwrap().value - expected_pmi).abs() < 1e-9);
        assert!(
            (rdkit_radius_of_gyration(&mol, &coords).unwrap().value - expected_radius).abs() < 1e-9
        );
        assert!((pmi(&mol, &coords).1 - expected_pmi).abs() < 1e-9);
    }
}

#[test]
fn checked_shape_descriptors_reject_wildcards_instead_of_treating_them_as_carbon() {
    use chematic_3d::rdkit_shape_descriptors::*;
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom::new(Element::C));
    builder.add_atom(Atom::wildcard());
    builder.add_atom(Atom::new(Element::N));
    builder.add_atom(Atom::new(Element::O));
    let mol = builder.build();
    let coords = Coords3D::new_zeroed(4);
    let functions: [DescriptorFn; 11] = [
        rdkit_pmi1,
        rdkit_pmi2,
        rdkit_pmi3,
        rdkit_npr1,
        rdkit_npr2,
        rdkit_radius_of_gyration,
        rdkit_inertial_shape_factor,
        rdkit_eccentricity,
        rdkit_asphericity,
        rdkit_spherocity_index,
        rdkit_pbf,
    ];
    for function in functions {
        assert!(matches!(
            function(&mol, &coords),
            Err(RdkitDescriptorError::UnsupportedElement {
                atom_index: 1,
                atomic_number: 0
            })
        ));
    }
}

#[test]
fn isotope_changes_all_mass_weighted_shape_apis_but_not_unweighted_ones() {
    use chematic_3d::rdkit_shape_descriptors::*;
    use chematic_3d::{asphericity, eccentricity, npr1, npr2, pmi1, pmi2, pmi3};
    let build = |isotope: Option<u16>| {
        let mut b = MoleculeBuilder::new();
        for i in 0..4 {
            let mut atom = Atom::new(Element::C);
            if i == 0 {
                atom.isotope = isotope;
            }
            b.add_atom(atom);
        }
        b.build()
    };
    let natural = build(None);
    let labeled = build(Some(13));
    let mut coords = Coords3D::new_zeroed(4);
    for (i, [x, y, z]) in [[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]]
        .into_iter()
        .enumerate()
    {
        coords.set(AtomIdx(i as u32), Point3::new(x, y, z));
    }
    let native: [fn(&Molecule, &Coords3D) -> f64; 8] = [
        pmi1,
        pmi2,
        pmi3,
        npr1,
        npr2,
        radius_of_gyration,
        asphericity,
        eccentricity,
    ];
    for (i, function) in native.into_iter().enumerate() {
        let old = function(&natural, &coords);
        let new = function(&labeled, &coords);
        assert!(
            (new - old).abs() > 1e-12,
            "native descriptor {i}: {old} vs {new}"
        );
    }
    assert_ne!(pmi(&natural, &coords), pmi(&labeled, &coords));
    let weighted: [DescriptorFn; 9] = [
        rdkit_pmi1,
        rdkit_pmi2,
        rdkit_pmi3,
        rdkit_npr1,
        rdkit_npr2,
        rdkit_radius_of_gyration,
        rdkit_inertial_shape_factor,
        rdkit_eccentricity,
        rdkit_asphericity,
    ];
    for (i, function) in weighted.into_iter().enumerate() {
        let old = function(&natural, &coords).unwrap().value;
        let new = function(&labeled, &coords).unwrap().value;
        assert!(
            (new - old).abs() > 1e-12,
            "RDKit descriptor {i}: {old} vs {new}"
        );
    }
    for function in [rdkit_spherocity_index, rdkit_pbf] {
        assert_eq!(
            function(&natural, &coords).unwrap().value,
            function(&labeled, &coords).unwrap().value
        );
    }
}
