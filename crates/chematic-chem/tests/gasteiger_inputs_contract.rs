//! `gasteiger_charges_with`: default equality, extrema, inputs and errors.

use chematic_chem::{GasteigerError, GasteigerOptions, gasteiger_charges, gasteiger_charges_with};

fn parse(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

#[test]
fn default_options_give_the_same_charges_and_extrema() {
    let mol = parse("CC(=O)Oc1ccccc1C(=O)[O-]");
    let result = gasteiger_charges_with(&mol, &GasteigerOptions::default()).unwrap();
    assert_eq!(result.charges, gasteiger_charges(&mol));
    assert!(result.unparameterized_atoms.is_empty());
    assert!(result.non_finite_atoms.is_empty());
    let extrema = result.extrema().unwrap();
    assert!(extrema.max > 0.0 && extrema.min < 0.0);
    assert_eq!(extrema.max_abs, extrema.max.abs().max(extrema.min.abs()));
    assert_eq!(extrema.min_abs, extrema.max.abs().min(extrema.min.abs()));
}

#[test]
fn supplied_parameters_initial_charges_and_iterations_are_used() {
    let mol = parse("CO");
    let none = gasteiger_charges_with(
        &mol,
        &GasteigerOptions {
            iterations: 0,
            initial_charges: Some(vec![0.25, -0.25]),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(none.charges, vec![0.25, -0.25]);

    // Give the oxygen the sp3 carbon parameters.
    let changed = gasteiger_charges_with(
        &mol,
        &GasteigerOptions {
            parameters: vec![None, Some((7.98, 9.18, 1.88))],
            ..Default::default()
        },
    )
    .unwrap();
    assert!((changed.charges[1] - gasteiger_charges(&mol)[1]).abs() > 0.1);
}

#[test]
fn missing_parameters_are_reported_or_refused() {
    let mol = parse("[Na+].[Cl-]");
    let result = gasteiger_charges_with(&mol, &GasteigerOptions::default()).unwrap();
    assert_eq!(result.unparameterized_atoms.len(), 1);
    let strict = GasteigerOptions {
        strict: true,
        ..Default::default()
    };
    assert!(matches!(
        gasteiger_charges_with(&mol, &strict),
        Err(GasteigerError::MissingParameters { .. })
    ));
}

#[test]
fn bad_inputs_are_errors() {
    let mol = parse("CO");
    let error = |options: GasteigerOptions| gasteiger_charges_with(&mol, &options).err();
    assert!(matches!(
        error(GasteigerOptions {
            parameters: vec![None],
            ..Default::default()
        }),
        Some(GasteigerError::Length { .. })
    ));
    assert!(matches!(
        error(GasteigerOptions {
            initial_charges: Some(vec![0.0, f64::NAN]),
            ..Default::default()
        }),
        Some(GasteigerError::NotFinite { .. })
    ));
    assert!(matches!(
        error(GasteigerOptions {
            iterations: usize::MAX,
            ..Default::default()
        }),
        Some(GasteigerError::InvalidIterations { .. })
    ));
}

#[test]
fn each_component_keeps_its_supplied_charge() {
    let mol = parse("CO.CO");
    for iterations in [0, 1, 12] {
        let options = GasteigerOptions {
            iterations,
            initial_charges: Some(vec![0.5, 0.25, -0.5, -0.25]),
            ..GasteigerOptions::default()
        };
        let result = gasteiger_charges_with(&mol, &options).unwrap();
        assert!(result.non_finite_atoms.is_empty());
        let total = |atoms: [usize; 2]| -> f64 {
            atoms
                .iter()
                .map(|&i| result.charges[i] + result.hydrogen_charges[i])
                .sum()
        };
        assert!((total([0, 1]) - 0.75).abs() < 1e-12, "{iterations}");
        assert!((total([2, 3]) + 0.75).abs() < 1e-12, "{iterations}");
    }
}
