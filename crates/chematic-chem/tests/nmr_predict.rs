//! 1H / 13C shift estimates (`chematic_chem::predict_nmr_shifts`).

use chematic_chem::{
    NMR_SHIFT_MAX_ATOMS, NMR_SHIFT_METHOD, NmrNucleus, NmrShiftReport, ShiftRefusal,
    predict_nmr_shifts,
};
use chematic_smiles::parse;

fn report(smiles: &str, nucleus: NmrNucleus) -> NmrShiftReport {
    predict_nmr_shifts(&parse(smiles).unwrap(), nucleus).unwrap()
}

fn shifts(smiles: &str, nucleus: NmrNucleus) -> Vec<f64> {
    report(smiles, nucleus)
        .predictions
        .iter()
        .map(|p| p.shift)
        .collect()
}

/// Textbook values with a margin of a few typical errors: this guards the
/// feature keys against silently drifting away from the stored tables.
#[test]
fn common_molecules_are_close_to_measured_values() {
    let cases: [(&str, NmrNucleus, &[f64], f64); 6] = [
        ("CCO", NmrNucleus::Carbon13, &[18.1, 57.8], 8.0),
        (
            "CCOC(C)=O",
            NmrNucleus::Carbon13,
            &[14.2, 60.4, 171.1, 21.0],
            8.0,
        ),
        ("c1ccccc1", NmrNucleus::Carbon13, &[128.4], 5.0),
        ("CCO", NmrNucleus::Hydrogen1, &[1.22, 3.69], 0.5),
        ("c1ccccc1", NmrNucleus::Hydrogen1, &[7.34], 0.4),
        ("CC=O", NmrNucleus::Hydrogen1, &[2.20, 9.79], 0.6),
    ];
    for (smiles, nucleus, expected, margin) in cases {
        let found = shifts(smiles, nucleus);
        assert_eq!(found.len(), expected.len(), "{smiles}: {found:?}");
        for (value, wanted) in found.iter().zip(expected) {
            assert!(
                (value - wanted).abs() < margin,
                "{smiles} {}: {found:?} against {expected:?}",
                nucleus.label()
            );
        }
    }
}

#[test]
fn equivalent_atoms_share_one_signal() {
    let carbon = report("CC(C)(C)O", NmrNucleus::Carbon13);
    assert_eq!(carbon.method, NMR_SHIFT_METHOD);
    let nuclei: Vec<usize> = carbon.predictions.iter().map(|p| p.nuclei).collect();
    assert_eq!(nuclei, [3, 1]);
    assert!(carbon.predictions.iter().all(|p| p.uncertainty > 0.0));
    let proton = report("CC(C)(C)O", NmrNucleus::Hydrogen1);
    assert_eq!(proton.predictions.len(), 1);
    assert_eq!(proton.predictions[0].nuclei, 9);
}

#[test]
fn explicit_hydrogen_atoms_count_like_implicit_ones() {
    let explicit = shifts("[H]C([H])([H])O", NmrNucleus::Hydrogen1);
    assert_eq!(explicit, shifts("CO", NmrNucleus::Hydrogen1));
}

#[test]
fn atoms_without_an_estimate_are_reported_with_a_reason() {
    let reasons = |smiles, nucleus| -> Vec<&'static str> {
        report(smiles, nucleus)
            .unsupported
            .iter()
            .map(|u| u.reason.code())
            .collect()
    };
    assert_eq!(
        reasons("CO", NmrNucleus::Hydrogen1),
        [ShiftRefusal::HeteroatomHydrogen.code()]
    );
    assert_eq!(
        reasons("C[Zn]C", NmrNucleus::Carbon13),
        ["unsupported_element", "unsupported_element"]
    );
    assert_eq!(
        reasons("C[CH2]", NmrNucleus::Carbon13),
        ["radical", "radical"]
    );
    // A carbon between four fluorine-free but very unusual neighbours.
    assert_eq!(
        reasons("[Se]=C=[Se]", NmrNucleus::Carbon13),
        ["unseen_environment"]
    );
}

#[test]
fn oversized_molecules_are_refused() {
    let mol = parse(&"C".repeat(NMR_SHIFT_MAX_ATOMS + 1)).unwrap();
    let error = predict_nmr_shifts(&mol, NmrNucleus::Carbon13).unwrap_err();
    assert_eq!(error.atoms, NMR_SHIFT_MAX_ATOMS + 1);
    assert!(error.to_string().contains("shift prediction"));
}

#[cfg(feature = "serde")]
#[test]
fn a_report_becomes_a_spectrum_marked_as_predicted() {
    let spectrum = report("CCO", NmrNucleus::Carbon13).to_spectrum();
    assert_eq!(spectrum.nucleus, "13C");
    assert_eq!(
        spectrum.source.as_deref(),
        Some(&*format!("predicted: {NMR_SHIFT_METHOD}"))
    );
    assert_eq!(spectrum.peaks[0].assignment.as_deref(), Some("0"));
    assert!(spectrum.validate(&Default::default()).valid);
}

#[test]
fn fused_ring_carbons_are_close_to_measured_values() {
    // Naphthalene, one prediction per set of equivalent atoms: C2, C1, C4a.
    let found = shifts("c1ccc2ccccc2c1", NmrNucleus::Carbon13);
    let expected = [125.8, 127.9, 133.5];
    assert_eq!(found.len(), expected.len());
    for (value, wanted) in found.iter().zip(expected) {
        assert!((value - wanted).abs() < 5.0, "{found:?}");
    }
}

/// The large evaluation set hides the simplest molecules, so a new model could
/// lose accuracy on them unseen. Measured values in CDCl3 from Fulmer et al.,
/// Organometallics 2010, 29, 2176 (Table 2).
#[test]
fn common_solvents_stay_as_close_as_they_are() {
    let measured: [(&str, &[f64]); 13] = [
        ("CC(C)=O", &[30.92, 207.07]),
        ("CC#N", &[1.89, 116.43]),
        ("CC(=O)O", &[20.81, 175.99]),
        ("c1ccccc1", &[128.37]),
        ("C1CCCCC1", &[26.94]),
        ("ClCCl", &[53.52]),
        ("CCOCC", &[15.20, 65.91]),
        ("C1COCCO1", &[67.14]),
        ("CCO", &[18.41, 58.28]),
        ("CCOC(C)=O", &[14.19, 60.49, 171.36, 21.04]),
        ("CO", &[50.41]),
        ("C1CCOC1", &[25.62, 67.97]),
        ("CCN(CC)CC", &[11.61, 46.25]),
    ];
    let mut errors = Vec::new();
    for (smiles, expected) in measured {
        let mut found = shifts(smiles, NmrNucleus::Carbon13);
        let mut expected = expected.to_vec();
        assert_eq!(found.len(), expected.len(), "{smiles}: {found:?}");
        found.sort_by(f64::total_cmp);
        expected.sort_by(f64::total_cmp);
        errors.extend(found.iter().zip(&expected).map(|(a, b)| (a - b).abs()));
    }
    let mean = errors.iter().sum::<f64>() / errors.len() as f64;
    // 1.50 ppm with chematic-additive-nmrexp-4 (1.93 with -3).
    assert!(
        mean < 1.6,
        "mean error {mean:.3} ppm over {} signals",
        errors.len()
    );
}
