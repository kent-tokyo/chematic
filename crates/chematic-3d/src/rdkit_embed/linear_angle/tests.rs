use super::*;

#[test]
fn matches_wheel_energy_and_gradient_in_3d_and_4d() {
    let cases: serde_json::Value =
        serde_json::from_str(include_str!("rdkit_wheel_fixture.json")).unwrap();
    for case in cases.as_array().unwrap() {
        let dim = case["dimension"].as_u64().unwrap() as usize;
        let coords: Vec<_> = case["coordinates"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let terms = case["terms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| LinearAngleTerm {
                atoms: std::array::from_fn(|i| v[i].as_u64().unwrap() as usize),
                force_constant: v[5].as_f64().unwrap(),
            })
            .collect();
        let field = LinearAngleField::new(3, terms).unwrap();
        let value = field.evaluate(&coords, dim).unwrap();
        assert!((value.energy - case["energy"].as_f64().unwrap()).abs() < 1e-8);
        for (got, want) in value
            .gradient
            .iter()
            .zip(case["gradient"].as_array().unwrap())
        {
            assert!(
                (got - want.as_f64().unwrap()).abs() < 1e-8,
                "dim {dim}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn collects_sp_angles_and_rejects_bad_inputs() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC#CC").unwrap());
    let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
    let angles = super::super::collect_bonds_and_angles(&view);
    let field = LinearAngleField::from_bonds_and_angles(mol.atom_count(), &angles).unwrap();
    assert!(!field.terms.is_empty());
    assert_eq!(
        field.terms.len(),
        angles.angles.iter().filter(|a| a[3] != 0).count()
    );
    assert!(
        LinearAngleField::new(
            3,
            vec![LinearAngleTerm {
                atoms: [0, 1, 1],
                force_constant: 0.1
            }]
        )
        .is_err()
    );
    assert!(field.evaluate(&[], 3).is_err());
    assert!(
        field
            .evaluate(&vec![f64::NAN; mol.atom_count() * 3], 3)
            .is_err()
    );
}

#[test]
fn regular_geometry_gradient_matches_finite_difference() {
    let field = LinearAngleField::new(
        3,
        vec![LinearAngleTerm {
            atoms: [0, 1, 2],
            force_constant: 0.1,
        }],
    )
    .unwrap();
    let coords = [1.0, 0.3, 0.2, -0.2, 0.1, 0.4, -0.8, 0.7, 1.1];
    let value = field.evaluate(&coords, 3).unwrap();
    for i in 0..coords.len() {
        let mut plus = coords;
        let mut minus = coords;
        plus[i] += 1e-6;
        minus[i] -= 1e-6;
        let numerical = (field.evaluate(&plus, 3).unwrap().energy
            - field.evaluate(&minus, 3).unwrap().energy)
            / 2e-6;
        assert!((value.gradient[i] - numerical).abs() < 1e-5 * (1.0 + numerical.abs()));
    }
}
