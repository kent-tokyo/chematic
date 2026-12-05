use super::*;

fn molecule(smiles: &str) -> MolHandle {
    MolHandle {
        inner: Rc::new(chematic_smiles::parse(smiles).unwrap()),
    }
}

#[test]
fn rdkit_writer_and_structure_json_match_rust_api() {
    let mol = molecule("O=C1CC[C@H](C)N1CCc1ccccc1");
    assert_eq!(
        mol.rdkit_smarts(true, None).unwrap(),
        chematic_smiles::rdkit_smarts(&mol.inner, true, None).unwrap()
    );
    assert_eq!(mol.rdkit_murcko_scaffold().unwrap(), "O=C1CCCN1CCc1ccccc1");
    let centers: Vec<(usize, String)> =
        serde_json::from_str(&mol.rdkit_chiral_centers_json(true).unwrap()).unwrap();
    assert_eq!(centers, vec![(4, "S".into())]);
}

#[test]
fn rdkit_reader_results_preserve_atom_order_and_coords() {
    let result = rdkit_from_xyz_block("2\nethane\nC 0 0 0\nC 1.5 0 0\n").unwrap();
    assert_eq!(result.molecule().atom_count(), 2);
    let coords: Vec<[f64; 3]> = serde_json::from_str(&result.coords_json().unwrap()).unwrap();
    assert_eq!(coords, vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]);
}

#[test]
fn rdkit_alignment_matches_rust_api() {
    let mol = molecule("CCO");
    let probe = "[[1,0,0],[2,0,0],[3,0,0]]";
    let reference = "[[0,0,0],[1,0,0],[2,0,0]]";
    let json = mol
        .rdkit_best_alignment_json(probe, reference, 100, true, None)
        .unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert!(value["rmsd"].as_f64().unwrap() < 1e-12);
    assert_eq!(value["atom_map"].as_array().unwrap().len(), 3);
}

#[test]
fn rdkit_conformer_batch_rmsd_preserves_order() {
    let probe = molecule("CCO");
    let reference = molecule("OCC");
    let probes = r#"[
        [[0,0,0],[1,0,0],[1,1,0]],
        [[0,0,0],[1,0,0],[1,2,0]]
    ]"#;
    let references = r#"[
        [[1,1,0],[1,0,0],[0,0,0]],
        [[1,3,0],[1,0,0],[0,0,0]]
    ]"#;
    let pairwise: Vec<f64> = serde_json::from_str(
        &probe
            .rdkit_all_conformer_best_rms_json(probes, 100, true, None)
            .unwrap(),
    )
    .unwrap();
    assert_eq!(pairwise.len(), 1);
    assert!(pairwise[0] > 0.1);

    let to_reference: Vec<f64> = serde_json::from_str(
        &probe
            .rdkit_all_conformer_best_rms_to_reference_json(
                &reference, probes, references, 100, true, None,
            )
            .unwrap(),
    )
    .unwrap();
    assert_eq!(to_reference.len(), 4);
    assert!(to_reference[0] < 1e-7);
    assert!(to_reference[2] > 0.1);
}

#[test]
fn rdkit_embed_and_bounds_have_atom_aligned_shapes() {
    let mol = molecule("[H]OC([H])([H])C([H])([H])[H]");
    let coords: Vec<[f64; 3]> =
        serde_json::from_str(&mol.rdkit_embed_json(42, 0).unwrap()).unwrap();
    let bounds: Vec<Vec<f64>> =
        serde_json::from_str(&mol.rdkit_bounds_matrix_json(true, true, false).unwrap()).unwrap();
    assert_eq!(coords.len(), mol.atom_count());
    let plain: Vec<[f64; 3]> = serde_json::from_str(
        &mol.rdkit_embed_with_torsion_options_json(42, 0, true, false)
            .unwrap(),
    )
    .unwrap();
    assert_eq!(plain.len(), mol.atom_count());
    let v4: Vec<[f64; 3]> =
        serde_json::from_str(&mol.etdg_v4_sequential_json(42, 0, false, true).unwrap()).unwrap();
    assert_eq!(v4.len(), mol.atom_count());
    assert_eq!(bounds.len(), mol.atom_count());
    assert!(bounds.iter().all(|row| row.len() == mol.atom_count()));
}

#[test]
fn torsion_search_json_returns_checked_molecule_order_coordinates() {
    let mol = crate::mol_reactions::add_hydrogens(&molecule("CCCO"));
    let text = mol
        .etkdg_mmff_torsion_search_json(1, 2, 42, 0, 200, Some(0.01))
        .unwrap();
    let rows: Vec<serde_json::Value> = serde_json::from_str(&text).unwrap();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["status"], 0);
    let coords: Vec<[f64; 3]> = serde_json::from_value(rows[0]["coords"].clone()).unwrap();
    assert_eq!(coords.len(), mol.atom_count());
    let field =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&mol.inner, &coords, 100.0, true).unwrap();
    let flat = coords.as_flattened();
    let mut gradient = vec![0.0; flat.len()];
    field.gradient(flat, &mut gradient);
    assert!(gradient.iter().all(|g| g.is_finite() && g.abs() <= 0.01));
    assert!((rows[0]["energy"].as_f64().unwrap() - field.energy(flat)).abs() < 1e-8);
}

#[test]
fn internal_coordinate_constraints_are_available_without_js_runtime() {
    let mol = molecule("CCCC");
    let constraints = r#"{
        "bondLengths":[{"atom1":0,"atom2":1,"target":1.8,"tolerance":0.01}],
        "bondAngles":[{"atom1":0,"center":1,"atom2":2,"targetDegrees":100.0,"toleranceDegrees":1.0}],
        "torsions":[{"atom1":0,"atom2":1,"atom3":2,"atom4":3,"targetDegrees":60.0,"toleranceDegrees":2.0}]
    }"#;
    let bounds: Vec<Vec<f64>> = serde_json::from_str(
        &mol.rdkit_bounds_matrix_with_constraints_json(constraints, true, true, false)
            .unwrap(),
    )
    .unwrap();
    assert!((1.79..=1.81).contains(&bounds[1][0]));

    let coords: Vec<[f64; 3]> = serde_json::from_str(
        &mol.rdkit_embed_with_constraints_json(constraints, 42, 0)
            .unwrap(),
    )
    .unwrap();
    assert_eq!(coords.len(), 4);
    assert!(coords.iter().flatten().all(|value| value.is_finite()));

    let v4: Vec<[f64; 3]> = serde_json::from_str(
        &mol.rdkit_embed_with_constraints_and_version_json(constraints, 42, 0, 4)
            .unwrap(),
    )
    .unwrap();
    assert_eq!(v4.len(), 4);
    let distance = (0..3)
        .map(|k| (v4[0][k] - v4[1][k]).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!((distance - 1.8).abs() < 0.05);
}

#[test]
fn corrected_etkdg_sixfold_gradient_is_opt_in() {
    let mol = crate::mol_reactions::add_hydrogens(&molecule("CCN(C)C"));
    let corrected: Vec<[f64; 3]> =
        serde_json::from_str(&mol.etkdg_embed_corrected_json(42, 0).unwrap()).unwrap();
    let repeated: Vec<[f64; 3]> =
        serde_json::from_str(&mol.etkdg_embed_corrected_json(42, 0).unwrap()).unwrap();
    let compatible: Vec<[f64; 3]> =
        serde_json::from_str(&mol.rdkit_embed_json(42, 0).unwrap()).unwrap();
    assert_eq!(corrected, repeated);
    assert_ne!(corrected, compatible);
    assert!(corrected.iter().flatten().all(|value| value.is_finite()));
}
