use super::*;

#[test]
fn interruptible_uff_matches_ordinary_and_preserves_interrupted_coordinates() {
    use crate::rdkit_mmff::tests::{COORDS, paracetamol};
    let field = RdkitUffField::new(&paracetamol(), &COORDS, 10.0, true);
    for limit in [0, 1, 200] {
        let mut expected = COORDS.as_flattened().to_vec();
        let mut actual = expected.clone();
        let (status, energy) = field.optimize(&mut expected, limit);
        let result = field.optimize_interruptible(&mut actual, limit, || false);
        let RdkitUffInterruptibleOptimization::Finished {
            status: actual_status,
            energy: actual_energy,
            ..
        } = result
        else {
            panic!("unexpected cancellation")
        };
        assert_eq!((actual_status, actual_energy), (status, energy));
        assert_eq!(actual, expected);
    }
    let mut coords = COORDS.as_flattened().to_vec();
    let original = coords.clone();
    assert_eq!(
        field.optimize_interruptible(&mut coords, 200, || true),
        RdkitUffInterruptibleOptimization::Interrupted {
            completed_iterations: 0,
            energy_at_position: None
        }
    );
    assert_eq!(coords, original);
    let mut polls = 0;
    let result = field.optimize_interruptible(&mut coords, 200, || {
        polls += 1;
        polls == 20
    });
    let RdkitUffInterruptibleOptimization::Interrupted {
        completed_iterations,
        energy_at_position: Some(energy),
    } = result
    else {
        panic!("expected interruption with known energy: {result:?}")
    };
    assert!(completed_iterations > 0);
    assert!((energy - field.energy(&coords)).abs() < 1e-10);
}

/// RDKit 2026.03.1 `UFFGetMoleculeForceField(vdwThresh=10)`:
/// `CalcEnergy()` and `Minimize(maxIts=200)` on paracetamol.
#[test]
fn uff_matches_rdkit_with_platform_tolerance() {
    use crate::rdkit_mmff::tests::{COORDS, paracetamol};
    let mol = paracetamol();
    assert!(rdkit_uff_has_all_params(&mol));
    let ff = RdkitUffField::new(&mol, &COORDS, 10.0, true);
    let mut pos = COORDS.as_flattened().to_vec();
    assert!((ff.energy(&pos) - 40.395092089572906).abs() <= 1e-12);
    let (status, e) = ff.optimize(&mut pos, 200);
    assert_eq!(status, 0);
    assert!((e - 19.492409722746174).abs() <= 1e-9);
    assert!((pos[0] - 3.764669178348734).abs() <= 1e-6);
}

#[test]
fn int_pow_matches_rdkit_recursion() {
    let x = 1.2345678901234567_f64;
    assert_eq!(int_pow(x, 5), (x * x) * (x * x) * x);
    assert_eq!(int_pow(x, 6), ((x * x) * x) * ((x * x) * x));
    let six = ((x * x) * x) * ((x * x) * x);
    assert_eq!(int_pow(x, 13), six * six * x);
}

#[test]
fn param_table_is_sorted_and_has_common_types() {
    assert!(UFF_PARAMS.windows(2).all(|w| w[0].0 < w[1].0));
    for l in [
        "C_3", "C_R", "C_2", "C_1", "N_3", "N_R", "O_3", "O_R", "H_", "S_3+2", "Cl",
    ] {
        assert!(params_for(l).is_some(), "{l}");
    }
}

#[test]
fn restrained_uff_matches_rdkit_constraint_contribs() {
    use crate::rdkit_mmff::tests::{COORDS, add_reference_restraints, paracetamol};
    // RDKit 2026.09.2: UFFGetMoleculeForceField + UFFAdd*Constraint +
    // AddFixedPoint(2) on COORDS; CalcEnergy, then Minimize(maxIts=2000).
    const RDKIT_RESTRAINED: f64 = 699.941368293819;
    const RDKIT_MINIMIZED: f64 = 38.74632570870711;
    let mut field = RdkitUffField::new(&paracetamol(), &COORDS, 10.0, true);
    let reference = COORDS.as_flattened().to_vec();
    add_reference_restraints(field.restraints_mut(), &reference);
    assert_eq!(field.restraints().counts().fixed_points, 1);
    assert!((field.energy(&reference) - RDKIT_RESTRAINED).abs() < 1e-8);
    let mut pos = reference.clone();
    let (status, energy) = field.optimize(&mut pos, 2000);
    assert_eq!(status, 0);
    assert!((energy - RDKIT_MINIMIZED).abs() < 1e-5, "{energy}");
    assert_eq!(&pos[6..9], &reference[6..9]);
    let mut again = reference.clone();
    assert_eq!(field.minimize(&mut again, 2000, 1e-4), 0);
    assert_eq!(again, pos);
}

#[test]
fn int_pow_matches_rdkit_recursive_halving_bit_for_bit() {
    fn reference(x: f64, n: u32) -> f64 {
        match n {
            0 => 1.0,
            1 => x,
            _ => {
                let half = reference(x, n / 2);
                if n.is_multiple_of(2) {
                    half * half
                } else {
                    half * half * x
                }
            }
        }
    }
    for x in [0.3, 0.917_234_5, 1.0, 1.000_000_1, 1.733, 2.5e-3, 7.1] {
        for n in 0..=20 {
            assert_eq!(
                int_pow(x, n).to_bits(),
                reference(x, n).to_bits(),
                "{x}^{n}"
            );
        }
    }
}

#[test]
fn uff_report_evaluates_returned_position_and_preserves_optimizer_status() {
    use crate::rdkit_mmff::tests::{COORDS, paracetamol};
    let field = RdkitUffField::new(&paracetamol(), &COORDS, 10.0, true);
    for limit in [0, 1, 200] {
        let mut expected = COORDS.as_flattened().to_vec();
        let mut actual = expected.clone();
        let (status, cached_energy) = field.optimize(&mut expected, limit);
        let report = field.optimize_with_report(&mut actual, limit).unwrap();
        assert_eq!(actual, expected);
        assert_eq!(
            (report.status, report.cached_energy),
            (status, cached_energy)
        );
        assert_eq!(report.energy_at_position, field.energy(&actual));
        let mut gradient = vec![0.0; actual.len()];
        field.gradient(&actual, &mut gradient);
        assert_eq!(
            report.max_abs_gradient,
            gradient.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
        );
    }
    let mut wrong_count = vec![0.0; 3];
    assert!(field.optimize_with_report(&mut wrong_count, 1).is_err());
    let mut nonfinite = COORDS.as_flattened().to_vec();
    nonfinite[0] = f64::NAN;
    assert!(field.optimize_with_report(&mut nonfinite, 1).is_err());
}
