use super::*;
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

fn molecule(n: usize, bonds: &[[usize; 2]]) -> Molecule {
    let mut b = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n).map(|_| b.add_atom(Atom::new(Element::C))).collect();
    for &[i, j] in bonds {
        b.add_bond(atoms[i], atoms[j], BondOrder::Single).unwrap();
    }
    b.build()
}

#[test]
fn reference_base_contributions_match_wheel_assisted_fixture() {
    let rows: serde_json::Value =
        serde_json::from_str(include_str!("rdkit_wheel_fixture.json")).unwrap();
    for row in rows.as_array().unwrap() {
        let dim = row["dim"].as_u64().unwrap() as usize;
        let coords: Vec<f64> = row["coords"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        let n = coords.len() / dim;
        let bonds: Vec<[usize; 2]> = row["bonds"]
            .as_array()
            .unwrap()
            .iter()
            .map(|b| {
                [
                    b[0].as_u64().unwrap() as usize,
                    b[1].as_u64().unwrap() as usize,
                ]
            })
            .collect();
        let raw: Vec<f64> = row["bounds"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        let chiral: Vec<ChiralSet> = row["chiral"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| ChiralSet {
                idx: v["idx"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap() as usize)
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap(),
                vol_lower: v["lower"].as_f64().unwrap(),
                vol_upper: v["upper"].as_f64().unwrap(),
                in_fused_small_rings: false,
            })
            .collect();
        let field = AioBaseField::new(
            &molecule(n, &bonds),
            &BoundsMatrix::from_raw(n, raw),
            &chiral,
            dim,
            row["distance_scale"].as_f64().unwrap(),
        )
        .unwrap();
        let compat = field
            .evaluate(&coords, AioGradientMode::RdkitCompatible)
            .unwrap();
        let corrected = field.evaluate(&coords, AioGradientMode::Corrected).unwrap();
        assert!((compat.energy - row["energy"].as_f64().unwrap()).abs() < 1e-9);
        assert_eq!(compat.energy, corrected.energy);
        let want = row["gradient"].as_array().unwrap();
        for i in 0..coords.len() {
            assert!(
                (compat.gradient[i] - want[i].as_f64().unwrap()).abs() < 1e-9,
                "dim {dim} index {i}: {} vs {}",
                compat.gradient[i],
                want[i]
            );
        }
        if dim == 3 {
            assert_eq!(compat, corrected);
        }
        for i in 0..coords.len() {
            let mut plus = coords.clone();
            let mut minus = coords.clone();
            plus[i] += 1e-6;
            minus[i] -= 1e-6;
            let ep = field
                .evaluate(&plus, AioGradientMode::Corrected)
                .unwrap()
                .energy;
            let em = field
                .evaluate(&minus, AioGradientMode::Corrected)
                .unwrap()
                .energy;
            let numerical = (ep - em) / 2e-6;
            assert!(
                (corrected.gradient[i] - numerical).abs() < 1e-5 * (1.0 + numerical.abs()),
                "dim {dim} index {i}: {} vs {numerical}",
                corrected.gradient[i]
            );
        }
    }
}

#[test]
fn corrected_mode_includes_harmonic_and_fourth_penalty_derivatives() {
    let mol = molecule(2, &[[0, 1]]);
    let mut b = BoundsMatrix::new(2);
    b.set_lower(0, 1, 0.0);
    b.set_upper(0, 1, 1.0);
    let field = AioBaseField::new(&mol, &b, &[], 4, 1.0).unwrap();
    let coords = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0];
    let a = field
        .evaluate(&coords, AioGradientMode::RdkitCompatible)
        .unwrap();
    let b = field.evaluate(&coords, AioGradientMode::Corrected).unwrap();
    assert_eq!(a.energy, b.energy);
    assert!((b.gradient[3] - a.gradient[3] + 10.0).abs() < 1e-12);
    assert!((b.gradient[7] - a.gradient[7] - 14.3).abs() < 1e-12);
    for i in [0, 1, 2, 4, 5, 6] {
        assert_eq!(a.gradient[i], b.gradient[i]);
    }
}

#[test]
fn topology_classifies_one_three_and_long_range_pairs() {
    let mol = molecule(4, &[[0, 1], [1, 2], [2, 3]]);
    let mut bounds = BoundsMatrix::new(4);
    for i in 1..4 {
        for j in 0..i {
            bounds.set_lower(i, j, 0.0);
            bounds.set_upper(i, j, 1.0);
        }
    }
    // In this chain, 0–3 is the only non-short pair.
    let coords = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0];
    let without = AioBaseField::new(&mol, &bounds, &[], 3, 0.0).unwrap();
    let with = AioBaseField::new(&mol, &bounds, &[], 3, 1.0).unwrap();
    let e0 = without
        .evaluate(&coords, AioGradientMode::RdkitCompatible)
        .unwrap()
        .energy;
    let e1 = with
        .evaluate(&coords, AioGradientMode::RdkitCompatible)
        .unwrap()
        .energy;
    assert!((e1 - e0 - 2.15 * 64.0).abs() < 1e-10);
}

#[test]
fn invalid_inputs_fail_closed() {
    let mol = molecule(2, &[[0, 1]]);
    let mut bounds = BoundsMatrix::new(2);
    bounds.set_lower(0, 1, 0.5);
    bounds.set_upper(0, 1, 2.0);
    assert!(matches!(
        AioBaseField::new(&mol, &BoundsMatrix::new(1), &[], 3, 1.0),
        Err(AioBaseFieldError::AtomCountMismatch { .. })
    ));
    assert!(matches!(
        AioBaseField::new(&mol, &bounds, &[], 2, 1.0),
        Err(AioBaseFieldError::InvalidDimension { .. })
    ));
    assert!(matches!(
        AioBaseField::new(&mol, &bounds, &[], 3, f64::NAN),
        Err(AioBaseFieldError::InvalidScale)
    ));
    let bad = ChiralSet {
        idx: [0, 0, 1, 0, 1],
        vol_lower: -1.0,
        vol_upper: 1.0,
        in_fused_small_rings: false,
    };
    assert!(matches!(
        AioBaseField::new(&mol, &bounds, &[bad], 4, 1.0),
        Err(AioBaseFieldError::InvalidChiralSet { .. })
    ));
    let field = AioBaseField::new(&mol, &bounds, &[], 3, 1.0).unwrap();
    assert!(matches!(
        field.evaluate(&[0.0; 5], AioGradientMode::Corrected),
        Err(AioBaseFieldError::CoordinateCount { .. })
    ));
    let mut coords = [0.0; 6];
    coords[2] = f64::NAN;
    assert!(matches!(
        field.evaluate(&coords, AioGradientMode::Corrected),
        Err(AioBaseFieldError::NonFiniteCoordinate { index: 2 })
    ));
    bounds.set_upper(0, 1, 0.1);
    assert!(matches!(
        AioBaseField::new(&mol, &bounds, &[], 3, 1.0),
        Err(AioBaseFieldError::InvalidBounds { .. })
    ));
}
