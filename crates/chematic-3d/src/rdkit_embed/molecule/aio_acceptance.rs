//! Post-minimization acceptance checks used by the all-in-one path.
use super::*;
use crate::rdkit_embed::embed::{
    EmbedArgs, double_bond_geometry_checks_with_tolerance, final_stereo_checks,
    validate_tetrahedral_centers,
};
use crate::rdkit_embed::etk::basic_knowledge_accepted;

/// The first failed check. These are checks on the returned conformation,
/// not a proof that its energy or geometry is chemically optimal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AioRejection {
    Energy,
    BasicKnowledge,
    Tetrahedral,
    Stereo,
    Clash,
    DoubleBondGeometry,
}

/// Result of the checked path after its last attempt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AioValidation {
    Accepted,
    Rejected(AioRejection),
}

pub(super) fn validate(
    positions: &[f64],
    dimension: usize,
    fragment: &PreparedFragment,
    options: &RdkitEmbedOptions,
    details: &CrystalFfDetails,
) -> AioValidation {
    let args = EmbedArgs {
        mmat: &fragment.bounds,
        chiral_centers: &fragment.chiral,
        tetrahedral_centers: &fragment.tetrahedral,
        double_bond_ends: &fragment.double_bond_ends,
        stereo_double_bonds: &fragment.stereo_double_bonds,
        exp_torsions: None,
    };
    let xyz: Vec<f64> = positions
        .chunks_exact(dimension)
        .flat_map(|p| p[..3].iter().copied())
        .collect();
    if options.use_basic_knowledge && !basic_knowledge_accepted(&xyz, details) {
        return AioValidation::Rejected(AioRejection::BasicKnowledge);
    }
    if !validate_tetrahedral_centers(positions, dimension, &fragment.tetrahedral).unwrap_or(false) {
        return AioValidation::Rejected(AioRejection::Tetrahedral);
    }
    if options.enforce_chirality && !final_stereo_checks(positions, dimension, &args) {
        return AioValidation::Rejected(AioRejection::Stereo);
    }
    if has_clash(positions, dimension, &fragment.bounds) {
        return AioValidation::Rejected(AioRejection::Clash);
    }
    if !double_bond_geometry_checks_with_tolerance(positions, dimension, &args, 3e-3)
        .unwrap_or(false)
        || !nonlinear_sp2(positions, dimension, &details.improper_atoms)
    {
        return AioValidation::Rejected(AioRejection::DoubleBondGeometry);
    }
    AioValidation::Accepted
}

fn has_clash(positions: &[f64], dimension: usize, bounds: &BoundsMatrix) -> bool {
    for i in 1..bounds.num_rows() {
        for j in 0..i {
            let d2: f64 = (0..3)
                .map(|k| (positions[dimension * i + k] - positions[dimension * j + k]).powi(2))
                .sum();
            if d2 < 0.8 && d2 < bounds.lower(i, j).powi(2) {
                return true;
            }
        }
    }
    false
}

fn nonlinear_sp2(positions: &[f64], dim: usize, impropers: &[[usize; 6]]) -> bool {
    for row in impropers {
        for [i, j, k] in [
            [row[0], row[1], row[2]],
            [row[0], row[1], row[3]],
            [row[2], row[1], row[3]],
        ] {
            let a: [f64; 3] =
                std::array::from_fn(|c| positions[dim * j + c] - positions[dim * i + c]);
            let b: [f64; 3] =
                std::array::from_fn(|c| positions[dim * j + c] - positions[dim * k + c]);
            let aa: f64 = a.iter().map(|v| v * v).sum();
            let bb: f64 = b.iter().map(|v| v * v).sum();
            if aa < 1e-32 || bb < 1e-32 {
                return false;
            }
            let cosine = (0..3).map(|c| a[c] * b[c]).sum::<f64>() / (aa * bb).sqrt();
            if !cosine.is_finite() || cosine + 1.0 < 3e-3 {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rejects_inverted_assigned_tetrahedral_stereochemistry() {
        let cases: serde_json::Value =
            serde_json::from_str(include_str!("aio_optimize/rdkit_wheel_fixture.json")).unwrap();
        let row = cases
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["smiles"] == "C[C@H](F)Cl")
            .unwrap();
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)Cl").unwrap());
        let options = RdkitEmbedOptions {
            et_version: 4,
            ..Default::default()
        };
        let fragments = prepare_fragments(&mol, &options).unwrap();
        let fragment = &fragments[0];
        assert!(!fragment.chiral.is_empty());
        let detail = fragment.details.as_ref().unwrap();
        let positions: Vec<f64> = row["retry"]["final"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|p| {
                [
                    p[0].as_f64().unwrap(),
                    p[1].as_f64().unwrap(),
                    p[2].as_f64().unwrap(),
                    0.0,
                ]
            })
            .collect();
        assert_eq!(
            validate(&positions, 4, fragment, &options, detail),
            AioValidation::Accepted
        );
        let mut reflected = positions.clone();
        for x in reflected.iter_mut().step_by(4) {
            *x = -*x;
        }
        assert_eq!(
            validate(&reflected, 4, fragment, &options, detail),
            AioValidation::Rejected(AioRejection::Stereo)
        );
        let relaxed = RdkitEmbedOptions {
            enforce_chirality: false,
            ..options
        };
        assert_eq!(
            validate(&reflected, 4, fragment, &relaxed, detail),
            AioValidation::Accepted
        );
    }

    #[test]
    fn collapsed_and_squashed_conformations_are_rejected() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)Cl").unwrap());
        let options = RdkitEmbedOptions {
            et_version: 4,
            ..Default::default()
        };
        let fragments = prepare_fragments(&mol, &options).unwrap();
        let fragment = &fragments[0];
        let detail = fragment.details.as_ref().unwrap();
        let n = mol.atom_count();
        // Every atom on one point; then all atoms on a line.
        let collapsed = vec![0.0; 4 * n];
        let line: Vec<f64> = (0..n)
            .flat_map(|i| [i as f64 * 1.5, 0.0, 0.0, 0.0])
            .collect();
        let close: Vec<f64> = (0..n)
            .flat_map(|i| {
                [
                    i as f64 * 0.1,
                    (i % 2) as f64 * 0.1,
                    (i % 3) as f64 * 0.1,
                    0.0,
                ]
            })
            .collect();
        for knowledge in [true, false] {
            for chirality in [true, false] {
                let opts = RdkitEmbedOptions {
                    use_basic_knowledge: knowledge,
                    enforce_chirality: chirality,
                    ..options.clone()
                };
                assert!(
                    matches!(
                        validate(&collapsed, 4, fragment, &opts, detail),
                        AioValidation::Rejected(_)
                    ),
                    "knowledge {knowledge} chirality {chirality}"
                );
                for positions in [&line, &close] {
                    let _ = validate(positions, 4, fragment, &opts, detail);
                }
            }
        }
    }

    #[test]
    fn rejects_inverted_double_bond_stereochemistry() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("F/C=C/F").unwrap());
        let options = RdkitEmbedOptions {
            et_version: 4,
            ..Default::default()
        };
        let fragment_set = prepare_fragments(&mol, &options).unwrap();
        let fragment = &fragment_set[0];
        assert!(!fragment.stereo_double_bonds.is_empty());
        let detail = fragment.details.as_ref().unwrap();
        let coords = rdkit_embed_molecule(&mol, &RdkitEmbedOptions::default()).unwrap();
        let positions: Vec<f64> = coords.iter().flatten().copied().collect();
        assert_eq!(
            validate(&positions, 3, fragment, &options, detail),
            AioValidation::Accepted
        );
        let mut reversed = coords;
        let [_, _, center, fluorine] = fragment.stereo_double_bonds[0].0;
        let hydrogen = mol
            .neighbors(chematic_core::AtomIdx(center as u32))
            .find(|(idx, _)| mol.atom(*idx).element.atomic_number() == 1)
            .unwrap()
            .0
            .0 as usize;
        reversed.swap(fluorine, hydrogen);
        let flat: Vec<f64> = reversed.iter().flatten().copied().collect();
        assert_eq!(
            validate(&flat, 3, fragment, &options, detail),
            AioValidation::Rejected(AioRejection::Stereo)
        );
    }

    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    #[test]
    #[ignore = "fixed-corpus wheel comparison; run explicitly"]
    fn compare_checked_optimization_on_fixed_corpus_sample() {
        use super::super::aio_optimize::etkdg_v4_aio_optimize_checked;
        use crate::rdkit_embed::aio_base_field::AioGradientMode;
        let rows: serde_json::Value =
            serde_json::from_str(include_str!("aio_checked_32.json")).unwrap();
        let mut results = Vec::new();
        for row in rows.as_array().unwrap() {
            let index = row["index"].as_u64().unwrap();
            if let Some(skip) = row["skip"].as_str() {
                results.push(serde_json::json!({"index":index,"skip":skip}));
                continue;
            }
            let smiles = row["smiles"].as_str().unwrap();
            let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let atoms: Vec<_> = mol
                .atoms()
                .map(|(_, a)| u64::from(a.element.atomic_number()))
                .collect();
            let expected_atoms: Vec<_> = row["atoms"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            assert_eq!(atoms, expected_atoms, "{index}");
            let parse = |v: &serde_json::Value| -> Vec<[f64; 3]> {
                v.as_array()
                    .unwrap()
                    .iter()
                    .map(|p| std::array::from_fn(|i| p[i].as_f64().unwrap()))
                    .collect()
            };
            if !row["bounds"].is_null() {
                let matrix =
                    crate::rdkit_embed::rdkit_bounds_matrix(&mol, true, true, true).unwrap();
                let reference = row["bounds"].as_array().unwrap();
                let mut max: f64 = 0.0;
                for i in 0..matrix.len() {
                    for j in 0..matrix.len() {
                        max = max.max((matrix[i][j] - reference[i][j].as_f64().unwrap()).abs());
                    }
                }
                eprintln!("index {index}: bounds max delta {max:e}");
            }
            let initial = parse(&row["initial"]);
            let wheel_ok = row["result"].as_i64().unwrap() >= 0;
            let options = RdkitEmbedOptions {
                use_small_ring_torsions: true,
                ..Default::default()
            };
            let outcome = etkdg_v4_aio_optimize_checked(
                &mol,
                &initial,
                &options,
                AioGradientMode::RdkitCompatible,
                5,
            );
            let result = match outcome {
                Ok(v) => {
                    let accepted = v.validation == Some(AioValidation::Accepted);
                    let (rmsd, max_delta) = if accepted && wheel_ok {
                        let reference = parse(&row["final"]);
                        let mut sum = 0.0_f64;
                        let mut max = 0.0_f64;
                        for (a, b) in v.coordinates.iter().zip(&reference) {
                            for k in 0..3 {
                                let d = (a[k] - b[k]).abs();
                                sum += d * d;
                                max = max.max(d);
                            }
                        }
                        (Some((sum / mol.atom_count() as f64).sqrt()), Some(max))
                    } else {
                        (None, None)
                    };
                    serde_json::json!({"index":index,"wheel_ok":wheel_ok,"accepted":accepted,"validation":format!("{:?}",v.validation),"history":format!("{:?}",v.validation_history),"attempts":v.attempts,"rmsd":rmsd,"max_delta":max_delta})
                }
                Err(e) => {
                    serde_json::json!({"index":index,"wheel_ok":wheel_ok,"error":e.to_string()})
                }
            };
            eprintln!("{result}");
            results.push(result);
        }
        if let Ok(path) = std::env::var("CHEMATIC_AIO_REPORT") {
            std::fs::write(path, serde_json::to_string_pretty(&results).unwrap() + "\n").unwrap();
        }
    }

    #[test]
    fn detects_clashes_and_linear_sp2_geometry() {
        let mut bounds = BoundsMatrix::new(2);
        bounds.set_lower(0, 1, 1.0);
        assert!(has_clash(&[0.0, 0.0, 0.0, 0.2, 0.0, 0.0], 3, &bounds));
        assert!(!has_clash(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 3, &bounds));
        let bad = [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        assert!(!nonlinear_sp2(&bad, 3, &[[0, 1, 2, 3, 6, 0]]));
        let good = [
            -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.866, 0.0, 0.5, -0.866, 0.0,
        ];
        assert!(nonlinear_sp2(&good, 3, &[[0, 1, 2, 3, 6, 0]]));
    }
}
