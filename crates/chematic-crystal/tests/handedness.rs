use chematic_core::Element;
use chematic_crystal::{
    FractionalCoord, Lattice, Occupancy, PeriodicSite, PeriodicStructure, SiteSpecies, parse_poscar,
};

const LEFT_HANDED_POSCAR: &str = "\
Left-handed triclinic cell
1.0
4 1 0
0 0 6
1 5 1
Na Cl
1 1
Direct
-0.125 0.25 1.5
0.375 0.625 0.125
";

#[test]
fn right_handed_basis_preserves_poscar_geometry() {
    let original = parse_poscar(LEFT_HANDED_POSCAR).unwrap().structure;
    let lattice = original.lattice();
    assert!(!lattice.is_right_handed());
    assert_eq!(lattice.signed_volume(), -114.0);
    assert_eq!(lattice.volume(), 114.0);

    let converted = original.to_right_handed();
    let right = converted.lattice();
    let [a, b, c] = lattice.matrix();
    assert_eq!(right.matrix(), [a, c, b]);
    assert!(right.is_right_handed());
    assert_eq!(right.signed_volume(), 114.0);
    assert_eq!(right.volume(), lattice.volume());

    assert_eq!(converted.composition(), original.composition());
    assert_eq!(converted.site_count(), original.site_count());
    for (before, after) in original.sites().iter().zip(converted.sites()) {
        let [x, y, z] = before.fractional.0;
        assert_eq!(after.fractional.0, [x, z, y]);
        assert_eq!(before.species, after.species);
        assert_eq!(before.label, after.label);

        let cart = lattice.frac_to_cart(before.fractional);
        assert_eq!(right.frac_to_cart(after.fractional), cart);
        assert_components_close(right.cart_to_frac(cart).0, after.fractional.0);
    }
    assert!(!original.lattice().is_right_handed());
    assert_ne!(converted.identity_digest(), original.identity_digest());
    assert_eq!(converted.to_right_handed(), converted);
}

#[test]
fn neighbors_preserve_geometry_after_image_axes_are_mapped() {
    let original = parse_poscar(LEFT_HANDED_POSCAR).unwrap().structure;
    let converted = original.to_right_handed();
    let before = original.neighbors_within(5.5).unwrap();
    let after = converted.neighbors_within(5.5).unwrap();
    assert_eq!(after.len(), before.len());
    assert!(before.iter().any(|pair| pair.image[1] != pair.image[2]));

    for pair in before {
        let [x, y, z] = pair.image;
        let mapped = after
            .iter()
            .find(|candidate| {
                candidate.center_index == pair.center_index
                    && candidate.neighbor_index == pair.neighbor_index
                    && candidate.image == [x, z, y]
            })
            .unwrap();
        assert_components_close(mapped.displacement, pair.displacement);
        assert!((mapped.distance - pair.distance).abs() < 1e-12);
    }
}

#[test]
fn right_handed_input_keeps_its_exact_identity() {
    let site = PeriodicSite::new(
        vec![
            SiteSpecies {
                element: Element::FE,
                occupancy: Occupancy::new(0.75).unwrap(),
            },
            SiteSpecies {
                element: Element::NI,
                occupancy: Occupancy::new(0.25).unwrap(),
            },
        ],
        FractionalCoord::new([0.125, -0.0, 0.75]),
        Some("metal1".to_owned()),
    )
    .unwrap();
    let original = PeriodicStructure::new(Lattice::cubic(3.0).unwrap(), vec![site]).unwrap();
    assert!(original.lattice().is_right_handed());
    assert_eq!(
        original.to_right_handed().identity_bytes(),
        original.identity_bytes(),
    );
}

#[test]
fn public_versions_match_the_workspace_package_version() {
    assert_eq!(chematic_crystal::VERSION, env!("CARGO_PKG_VERSION"));
    assert_eq!(chematic_core::VERSION, env!("CARGO_PKG_VERSION"));
}

fn assert_components_close(actual: [f64; 3], expected: [f64; 3]) {
    for (actual, expected) in actual.into_iter().zip(expected) {
        assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
    }
}
