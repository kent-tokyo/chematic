use super::super::dg::BoundsMatrix;
use super::super::gaussian_torsion::GaussianPeak;
use super::super::gaussian_torsion_field::GaussianTorsionTerm;
use super::super::linear_angle::{LinearAngleField, LinearAngleTerm};
use super::*;
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

fn fields(dim: usize) -> (AioBaseField, PlanarityField, GaussianTorsionField) {
    let mut b = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..4).map(|_| b.add_atom(Atom::new(Element::C))).collect();
    for i in 0..3 {
        b.add_bond(atoms[i], atoms[i + 1], BondOrder::Single)
            .unwrap();
    }
    let mol = b.build();
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in 0..i {
            bounds.set_lower(i, j, 1.0);
            bounds.set_upper(i, j, 2.5);
        }
    }
    let base = AioBaseField::new(&mol, &bounds, &[], dim, 1.0).unwrap();
    let planar = PlanarityField::from_impropers(4, &[[0, 1, 2, 3]], 0.001).unwrap();
    let torsion = GaussianTorsionField::new(
        4,
        vec![GaussianTorsionTerm {
            atoms: [0, 1, 2, 3],
            peaks: vec![GaussianPeak {
                height: 1.0,
                position: 0.0,
                width: 1.0,
            }],
            scale: 1.0,
        }],
    )
    .unwrap();
    (base, planar, torsion)
}

#[test]
fn sums_independent_terms_and_optimizes_in_3d_and_4d() {
    for dim in [3, 4] {
        let (base, planar, torsion) = fields(dim);
        let linear = LinearAngleField::new(
            4,
            vec![LinearAngleTerm {
                atoms: [0, 1, 2],
                force_constant: 0.1,
            }],
        )
        .unwrap();
        let field = CombinedField {
            linear_angle: &linear,
            base: &base,
            planarity: &planar,
            torsion: &torsion,
            dimension: dim,
            base_gradient: AioGradientMode::Corrected,
        };
        let xyz = [
            [0.1, 0.1, 0.2],
            [1.4, 0.0, 0.0],
            [2.2, 1.0, 0.1],
            [3.3, 0.9, 1.1],
        ];
        let mut coords: Vec<f64> = xyz
            .iter()
            .flat_map(|p| p.iter().copied().chain((dim == 4).then_some(0.2)))
            .collect();
        let v = field.evaluate(&coords).unwrap();
        let b = base.evaluate(&coords, AioGradientMode::Corrected).unwrap();
        let p = planar.evaluate(&coords, dim).unwrap();
        let a = linear.evaluate(&coords, dim).unwrap();
        let t = torsion.evaluate(&xyz).unwrap();
        assert!((v.energy - b.energy - p.energy - a.energy - t.energy).abs() < 1e-10);
        for i in 0..4 {
            for k in 0..dim {
                let expected = b.gradient[dim * i + k]
                    + p.gradient[dim * i + k]
                    + a.gradient[dim * i + k]
                    + if k < 3 { t.gradient[i][k] } else { 0.0 };
                assert!((v.gradient[dim * i + k] - expected).abs() < 1e-10);
            }
        }
        let result = field.minimize(&mut coords, 1e-4, 300).unwrap();
        assert!(result.status == 0 || result.status == 1);
        assert!(
            result.final_energy < result.initial_energy - 0.01,
            "{result:?}"
        );
        assert!((field.evaluate(&coords).unwrap().energy - result.final_energy).abs() < 1e-10);
    }
}

#[test]
fn failed_inputs_do_not_change_coordinates() {
    let (base, planar, torsion) = fields(3);
    let linear = LinearAngleField::new(4, vec![]).unwrap();
    let field = CombinedField {
        linear_angle: &linear,
        base: &base,
        planarity: &planar,
        torsion: &torsion,
        dimension: 3,
        base_gradient: AioGradientMode::Corrected,
    };
    let mut coords = vec![0.0; 12];
    let original = coords.clone();
    assert!(field.minimize(&mut coords, 1e-4, 300).is_err());
    assert_eq!(coords, original);
    assert!(matches!(
        field.minimize(&mut coords, f64::NAN, 300),
        Err(CombinedFieldError::InvalidOptions)
    ));
    assert_eq!(coords, original);
}

#[test]
fn minimizes_initial_coordinates_of_selected_molecules() {
    use super::super::etk::{CrystalFfDetails, add_basic_impropers, prepare_gaussian_v4_terms};
    use super::super::{RdkitEmbedOptions, rdkit_bounds_matrix, rdkit_embed_initial_molecule};
    for smiles in ["CCCCO", "CC(=O)NCC", "c1ccccc1CC", "CC#CC"] {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
        let n = mol.atom_count();
        let matrix = rdkit_bounds_matrix(&mol, true, true, true).unwrap();
        let bounds = BoundsMatrix::from_raw(n, matrix.into_iter().flatten().collect());
        let base = AioBaseField::new(&mol, &bounds, &[], 3, 1.0).unwrap();
        let mut details = CrystalFfDetails::default();
        add_basic_impropers(&view, &mut details);
        let planar = PlanarityField::from_crystal_details(n, &details, 0.001).unwrap();
        let (torsion, _) = prepare_gaussian_v4_terms(&view, &[], true, true, false, true).unwrap();
        let mut coords: Vec<f64> =
            rdkit_embed_initial_molecule(&mol, &RdkitEmbedOptions::default())
                .unwrap()
                .into_iter()
                .flatten()
                .collect();
        let linear = LinearAngleField::from_bonds_and_angles(
            n,
            &super::super::collect_bonds_and_angles(&view),
        )
        .unwrap();
        let field = CombinedField {
            linear_angle: &linear,
            base: &base,
            planarity: &planar,
            torsion: &torsion,
            dimension: 3,
            base_gradient: AioGradientMode::Corrected,
        };
        let result = field
            .minimize(&mut coords, 1e-4, 300)
            .unwrap_or_else(|e| panic!("{smiles}: {e}"));
        eprintln!("{smiles}: {result:?}");
        assert!(
            result.final_energy < result.initial_energy,
            "{smiles}: {result:?}"
        );
        assert!(coords.iter().all(|v| v.is_finite()));
    }
}

#[test]
fn dimensions_must_match_base_field() {
    let (base, planar, torsion) = fields(4);
    let linear = LinearAngleField::new(4, vec![]).unwrap();
    let field = CombinedField {
        linear_angle: &linear,
        base: &base,
        planarity: &planar,
        torsion: &torsion,
        dimension: 3,
        base_gradient: AioGradientMode::Corrected,
    };
    assert!(matches!(
        field.evaluate(&[0.0; 12]),
        Err(CombinedFieldError::InvalidDimension)
    ));
}

#[test]
fn staged_optimization_separates_energy_gate_and_preserves_invalid_input() {
    let (base, planar, torsion) = fields(3);
    let angle = LinearAngleField::new(4, vec![]).unwrap();
    let field = CombinedField {
        base: &base,
        linear_angle: &angle,
        planarity: &planar,
        torsion: &torsion,
        dimension: 3,
        base_gradient: AioGradientMode::Corrected,
    };
    let mut coords = vec![0.1, 0.1, 0.2, 1.4, 0.0, 0.0, 2.2, 1.0, 0.1, 3.3, 0.9, 1.1];
    let initial = field.evaluate_first_stage(&coords).unwrap().energy;
    let invalid = coords.clone();
    assert!(field.minimize_staged(&mut coords, 1e-3, 0).is_err());
    assert_eq!(coords, invalid);
    let result = field.minimize_staged(&mut coords, 1e-3, 4).unwrap();
    assert!((result.initial_energy - initial).abs() < 1e-12);
    assert_eq!(result.accepted_energy, result.final_energy / 4.0 < 0.1);
    assert!(result.final_runs <= 8);
    assert!((result.final_energy - field.evaluate(&coords).unwrap().energy).abs() < 1e-10);
}

#[test]
fn first_stage_checks_dimension_and_skips_a_satisfied_start() {
    let (base, planar, torsion) = fields(4);
    let angle = LinearAngleField::new(4, vec![]).unwrap();
    let mismatched = CombinedField {
        base: &base,
        linear_angle: &angle,
        planarity: &planar,
        torsion: &torsion,
        dimension: 3,
        base_gradient: AioGradientMode::RdkitCompatible,
    };
    assert!(matches!(
        mismatched.evaluate_first_stage(&[0.0; 12]),
        Err(CombinedFieldError::InvalidDimension)
    ));

    let (base, planar, torsion) = fields(3);
    let field = CombinedField {
        base: &base,
        linear_angle: &angle,
        planarity: &planar,
        torsion: &torsion,
        dimension: 3,
        base_gradient: AioGradientMode::RdkitCompatible,
    };
    // Every pair distance lies inside its [1.0, 2.5] bound.
    let mut square = vec![0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 1.5, 1.5, 0.0, 0.0, 1.5, 0.0];
    assert!(field.evaluate_first_stage(&square).unwrap().energy <= 1e-5);
    let result = field.minimize_staged(&mut square, 1e-3, 4).unwrap();
    assert_eq!(result.first_status, 0);
    assert!(square.iter().all(|v| v.is_finite()));

    let far = [
        0.0, 0.0, 0.0, 1e154, 0.0, 0.0, 0.0, 1e154, 0.0, 0.0, 0.0, 1e154,
    ];
    assert!(field.evaluate(&far).is_err());
    assert!(field.evaluate_first_stage(&far).is_err());
}

#[test]
fn staged_optimizer_reports_evaluation_failure() {
    let mut coordinates = vec![1.0, 2.0, 3.0];
    let original = coordinates.clone();
    let result = run_stage(&mut coordinates, 1e-4, 10, |_| {
        Err(CombinedFieldError::NonFiniteSum)
    });
    assert!(matches!(
        result,
        Err(CombinedFieldError::OptimizationFailed)
    ));
    assert_eq!(coordinates, original);
}
