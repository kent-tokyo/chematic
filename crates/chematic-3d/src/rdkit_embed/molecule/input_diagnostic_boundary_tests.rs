//! Boundary tests for RDKit-compatible molecule embedding.

use super::*;

#[test]
fn embedding_rejects_unsupported_experimental_torsion_versions() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCCO").unwrap());
    for version in [0, 3, u32::MAX] {
        let options = RdkitEmbedOptions {
            et_version: version,
            ..RdkitEmbedOptions::default()
        };
        let error = rdkit_embed_molecule(&molecule, &options).unwrap_err();
        assert!(
            matches!(error, RdkitEmbedError::Unsupported(_)),
            "{version}: {error}"
        );
        assert!(error.to_string().contains("ETversion"));
        assert!(matches!(
            rdkit_embed_multiple_confs(&molecule, 0, &options),
            Err(RdkitEmbedError::Unsupported(_))
        ));
        assert!(matches!(
            etkdg_embed_molecule_corrected(&molecule, &options),
            Err(RdkitEmbedError::Unsupported(_))
        ));
        assert!(matches!(
            PreparedCorrectedEmbedding::new(&molecule, &options),
            Err(RdkitEmbedError::Unsupported(_))
        ));
        assert!(matches!(
            rdkit_embed_molecule_with_coord_map(&molecule, &options, &[]),
            Err(RdkitEmbedError::Unsupported(_))
        ));
        assert!(matches!(
            rdkit_embed_molecule_with_constraints(
                &molecule,
                &options,
                &InternalCoordinateConstraints::default()
            ),
            Err(RdkitEmbedError::Unsupported(_))
        ));
    }
    for version in [1, 2, 4] {
        let options = RdkitEmbedOptions {
            et_version: version,
            ..RdkitEmbedOptions::default()
        };
        assert!(
            rdkit_embed_molecule(&molecule, &options).is_ok(),
            "{version}"
        );
    }
    let distance_only = RdkitEmbedOptions {
        et_version: 4,
        use_exp_torsion_angle_prefs: false,
        use_basic_knowledge: false,
        ..RdkitEmbedOptions::default()
    };
    assert!(rdkit_embed_molecule(&molecule, &distance_only).is_ok());
}

#[test]
fn embedding_rejects_empty_graphs_with_context() {
    let empty = chematic_core::MoleculeBuilder::new().build();
    let error = rdkit_embed_molecule(&empty, &RdkitEmbedOptions::default()).unwrap_err();
    assert_eq!(
        error,
        RdkitEmbedError::RdkitException("molecule has no atoms".into())
    );
    assert!(error.to_string().contains("molecule has no atoms"));
}

#[test]
fn plain_etdg_embeds_linear_ring_and_chiral_inputs() {
    let options = RdkitEmbedOptions {
        use_exp_torsion_angle_prefs: true,
        use_basic_knowledge: false,
        ..RdkitEmbedOptions::default()
    };
    for smiles in ["CC#CC", "c1ccccc1", "C[C@H](F)Cl"] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let coords = rdkit_embed_molecule(&molecule, &options).unwrap();
        assert_eq!(coords.len(), molecule.atom_count(), "{smiles}");
        assert!(coords.iter().flatten().all(|x| x.is_finite()), "{smiles}");
    }
}

#[test]
fn plain_etdg_matches_pinned_rdkit_coordinates_on_selected_examples() {
    let rows: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/fixtures/plain-etdg/rdkit-macos-arm64-2026.09.3.json"
    ))
    .unwrap();
    let options = RdkitEmbedOptions {
        use_exp_torsion_angle_prefs: true,
        use_basic_knowledge: false,
        ..RdkitEmbedOptions::default()
    };
    for row in rows.as_array().unwrap() {
        let smiles = row["smiles"].as_str().unwrap();
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let coords = rdkit_embed_molecule(&molecule, &options).unwrap();
        let reference = row["coords"].as_array().unwrap();
        assert_eq!(coords.len(), reference.len(), "{smiles}");
        let max_delta = coords
            .iter()
            .zip(reference)
            .flat_map(|(actual, expected)| {
                actual
                    .iter()
                    .zip(expected.as_array().unwrap())
                    .map(|(a, e)| (a - e.as_f64().unwrap()).abs())
            })
            .fold(0.0_f64, f64::max);
        assert!(max_delta < 0.01, "{smiles}: max delta {max_delta}");
    }
}

#[test]
fn embedding_error_variants_keep_actionable_context() {
    assert_eq!(
        RdkitEmbedError::Failed.to_string(),
        "RDKit embedding failed (EmbedMolecule returns -1)"
    );
    assert_eq!(
        RdkitEmbedError::from(BoundsInvariant("bad bounds")).to_string(),
        "RDKit embedding: RDKit raises: bad bounds"
    );
    assert!(
        RdkitEmbedError::from(EmbedError::BadDirection)
            .to_string()
            .contains("BadDirection")
    );
    assert!(
        RdkitEmbedError::from(InternalCoordinateConstraintError::TriangleSmoothingFailed)
            .to_string()
            .contains("invalid internal-coordinate constraint")
    );
    assert_eq!(
        RdkitEmbedMmffError::ForceField("missing parameters".into()).to_string(),
        "RDKit-compatible MMFF94: missing parameters"
    );
    assert_eq!(
        RdkitEmbedMmffError::from(RdkitEmbedError::Failed).to_string(),
        RdkitEmbedError::Failed.to_string()
    );
}

#[test]
fn ensemble_boundaries_do_not_construct_unrequested_conformers() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
    let options = RdkitEmbedOptions::default();
    assert!(
        rdkit_embed_multiple_confs(&molecule, 0, &options)
            .unwrap()
            .is_empty()
    );
    assert!(
        rdkit_embed_multiple_confs_mmff(&molecule, 0, &options, 50)
            .unwrap()
            .is_empty()
    );
    assert!(
        rdkit_embed_multiple_confs_mmff_diagnostics(&molecule, 0, &options, 50)
            .unwrap()
            .is_empty()
    );
    assert!(
        rdkit_embed_multiple_confs_mmff_adaptive(&molecule, 0, &options, 5, 5, 1)
            .unwrap()
            .is_empty()
    );
    assert!(
        rdkit_embed_multiple_confs_mmff_rescue(&molecule, 0, &options, 5, 5, 1)
            .unwrap()
            .is_empty()
    );
    let error =
        rdkit_embed_multiple_confs_mmff_gradient_rescue(&molecule, 0, &options, 5, 5, 1, f64::NAN)
            .unwrap_err();
    assert!(error.to_string().contains("finite and non-negative"));
    let error =
        rdkit_embed_multiple_confs_mmff_gradient_rescue(&molecule, 0, &options, 5, 5, 1, -0.1);
    assert!(error.unwrap_err().to_string().contains("non-negative"));

    let negative_seed = RdkitEmbedOptions {
        random_seed: -1,
        ..options.clone()
    };
    assert!(
        rdkit_embed_molecule(&molecule, &negative_seed)
            .unwrap_err()
            .to_string()
            .contains("randomSeed")
    );
}

#[test]
fn plain_distance_geometry_and_stereo_discovery_are_explicit() {
    let molecule =
        chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)Cl.C=C=C").unwrap());
    let view = chematic_smiles::rdkit_mol_view(&molecule).unwrap();
    let (chiral, tetrahedral) = find_chiral_sets(&view, None);
    assert!(!chiral.is_empty());
    assert!(tetrahedral.is_empty());
    let (ends, stereo) = find_double_bonds(&view, None);
    assert!(!ends.is_empty());
    assert!(stereo.is_empty());

    let plain = RdkitEmbedOptions {
        use_exp_torsion_angle_prefs: false,
        use_basic_knowledge: false,
        ..RdkitEmbedOptions::default()
    };
    let methane = chematic_chem::add_hydrogens(&chematic_smiles::parse("C").unwrap());
    assert_eq!(rdkit_embed_molecule(&methane, &plain).unwrap().len(), 5);
}

#[test]
fn embedding_covers_stereo_rings_fragments_and_constraints() {
    let cases = [
        "N[C@@H](C)C(=O)O",
        "F/C=C(/Cl)Br",
        "C1CC2CCC1C2",
        "C1CCCC/C=C/CCC1",
        "CC(=O)NC",
        "CCO.[Na+]",
    ];
    for text in cases {
        let parsed = chematic_smiles::parse(text).unwrap_or_else(|error| panic!("{text}: {error}"));
        let molecule = chematic_chem::add_hydrogens(&parsed);
        let options = RdkitEmbedOptions {
            random_seed: 17,
            max_iterations: 2,
            ..RdkitEmbedOptions::default()
        };
        if let Ok(coords) = rdkit_embed_molecule(&molecule, &options) {
            assert_eq!(coords.len(), molecule.atom_count(), "{text}");
            assert!(coords.iter().flatten().all(|value| value.is_finite()));
        }
        let bounds = rdkit_bounds_matrix(&molecule, true, true, true)
            .unwrap_or_else(|error| panic!("bounds {text}: {error}"));
        assert_eq!(bounds.len(), molecule.atom_count());
        assert!(bounds.iter().all(|row| row.len() == molecule.atom_count()));
    }

    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCO").unwrap());
    let constraints = InternalCoordinateConstraints {
        bond_lengths: vec![super::super::constraints::BondLengthConstraint {
            atom1: 0,
            atom2: 1,
            lower: 1.45,
            upper: 1.60,
        }],
        ..InternalCoordinateConstraints::default()
    };
    let matrix =
        rdkit_bounds_matrix_with_constraints(&molecule, &constraints, true, true, true).unwrap();
    assert!((1.45..=1.60).contains(&matrix[0][1]));
}

#[test]
fn quality_candidate_selection_is_finite_stable_and_bounded() {
    let candidate = |energy: f64, status: i32, marker: f64| RdkitMmffConformer {
        coords: vec![[marker, 0.0, 0.0]],
        status,
        energy,
    };
    assert!(select_quality_candidates(Vec::new(), Vec::new(), 0).is_empty());

    let non_finite = select_quality_candidates(
        vec![
            candidate(f64::NAN, 1, 1.0),
            candidate(f64::INFINITY, 0, 2.0),
        ],
        Vec::new(),
        1,
    );
    assert_eq!(non_finite.len(), 1);
    assert_eq!(non_finite[0].coords[0][0], 1.0);
    assert!(lowest_finite_energy(&non_finite).is_none());

    let selected = select_quality_candidates(
        vec![candidate(4.0, 1, 4.0), candidate(2.0, 1, 2.0)],
        vec![candidate(3.0, 0, 3.0), candidate(f64::NAN, 0, 9.0)],
        3,
    );
    assert_eq!(selected.len(), 3);
    assert_eq!(selected[0].energy, 2.0);
    assert_eq!(selected[1].energy, 3.0);
    assert_eq!(selected[2].energy, 4.0);
    assert_eq!(lowest_finite_energy(&selected), Some(2.0));
}

#[test]
fn sequential_gaussian_etdg_matches_selected_rdkit_wheel_coordinates() {
    let rows: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/fixtures/etdg-v4-sequential/rdkit-macos-arm64-2026.09.3.json"
    ))
    .unwrap();
    for row in rows.as_array().unwrap() {
        let smiles = row["smiles"].as_str().unwrap();
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let options = RdkitEmbedOptions {
            et_version: 4,
            use_basic_knowledge: false,
            ..RdkitEmbedOptions::default()
        };
        let coordinates = rdkit_embed_molecule(&molecule, &options).unwrap();
        let reference = row["coords"].as_array().unwrap();
        assert_eq!(coordinates.len(), reference.len(), "{smiles}");
        let delta = coordinates
            .iter()
            .zip(reference)
            .flat_map(|(a, b)| {
                a.iter()
                    .zip(b.as_array().unwrap())
                    .map(|(x, y)| (x - y.as_f64().unwrap()).abs())
            })
            .fold(0.0_f64, f64::max);
        assert!(delta < 0.01, "{smiles}: delta {delta}");
    }
}

#[test]
fn gaussian_etdg_accepts_internal_bounds_but_rejects_coordinate_maps() {
    use super::super::constraints::{
        BondAngleConstraint, BondLengthConstraint, TorsionAngleConstraint,
    };
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCCO").unwrap());
    let full = RdkitEmbedOptions {
        et_version: 4,
        ..RdkitEmbedOptions::default()
    };
    let empty = InternalCoordinateConstraints::default();
    assert_eq!(
        rdkit_embed_molecule(&molecule, &full).unwrap(),
        rdkit_embed_molecule_with_constraints(&molecule, &full, &empty).unwrap()
    );
    let constraints = InternalCoordinateConstraints {
        bond_lengths: vec![BondLengthConstraint::around(0, 1, 1.8, 0.01)],
        bond_angles: vec![BondAngleConstraint::around_degrees(0, 1, 2, 100.0, 1.0)],
        torsions: vec![TorsionAngleConstraint::around_degrees(
            0, 1, 2, 3, 60.0, 2.0,
        )],
    };
    let bounds =
        rdkit_bounds_matrix_with_constraints(&molecule, &constraints, true, true, true).unwrap();
    for basic in [false, true] {
        let options = RdkitEmbedOptions {
            use_basic_knowledge: basic,
            ..full.clone()
        };
        let coordinates =
            rdkit_embed_molecule_with_constraints(&molecule, &options, &constraints).unwrap();
        let distance = |i: usize, j: usize| {
            (0..3)
                .map(|k| (coordinates[i][k] - coordinates[j][k]).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        for (i, j) in [(0, 1), (0, 2), (0, 3)] {
            let observed = distance(i, j);
            assert!(
                observed >= bounds[j][i] - 0.05 && observed <= bounds[i][j] + 0.05,
                "basic={basic} pair {i}-{j}: {observed} outside [{}, {}]",
                bounds[j][i],
                bounds[i][j]
            );
        }
    }
    let invalid = InternalCoordinateConstraints {
        bond_lengths: vec![BondLengthConstraint::around(
            0,
            molecule.atom_count(),
            1.5,
            0.1,
        )],
        ..InternalCoordinateConstraints::default()
    };
    assert!(
        rdkit_embed_molecule_with_constraints(&molecule, &full, &invalid)
            .unwrap_err()
            .to_string()
            .contains("outside molecule")
    );
    assert!(matches!(
        rdkit_embed_molecule_with_coord_map(&molecule, &full, &[(0, [0.0, 0.0, 0.0])]),
        Err(RdkitEmbedError::Unsupported(_))
    ));
}

#[test]
fn gaussian_etdg_internal_bounds_follow_fragment_atom_remapping() {
    use super::super::constraints::BondLengthConstraint;
    let molecule = chematic_smiles::parse("CCCC.CCO").unwrap();
    let options = RdkitEmbedOptions {
        et_version: 4,
        ..RdkitEmbedOptions::default()
    };
    let constraints = InternalCoordinateConstraints {
        bond_lengths: vec![BondLengthConstraint::around(4, 5, 1.7, 0.01)],
        ..InternalCoordinateConstraints::default()
    };
    let coordinates =
        rdkit_embed_molecule_with_constraints(&molecule, &options, &constraints).unwrap();
    assert_eq!(coordinates.len(), molecule.atom_count());
    let distance = (0..3)
        .map(|k| (coordinates[4][k] - coordinates[5][k]).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!((distance - 1.7).abs() < 0.05, "{distance}");
}
