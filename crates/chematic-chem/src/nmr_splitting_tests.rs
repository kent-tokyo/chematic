use super::*;

/// The pattern of the signal on each listed carbon (SMILES atom index).
fn patterns(smiles: &str) -> Vec<(usize, usize, String)> {
    let mol = chematic_smiles::parse(smiles).unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    assert!(
        report
            .unsupported
            .iter()
            .all(|u| { u.reason == crate::nmr_predict::ShiftRefusal::HeteroatomHydrogen }),
        "{smiles}: {:?}",
        report.unsupported
    );
    let mut signals: Vec<_> = report
        .signals
        .iter()
        .map(|s| {
            (
                s.atoms.iter().map(|a| a.0 as usize).min().unwrap(),
                s.hydrogens,
                s.multiplicity.clone(),
            )
        })
        .collect();
    signals.sort();
    signals
}

fn check(smiles: &str, expected: &[(usize, usize, &str)]) {
    let got = patterns(smiles);
    let got: Vec<(usize, usize, &str)> = got.iter().map(|(a, h, m)| (*a, *h, m.as_str())).collect();
    assert_eq!(got, expected, "{smiles}");
}

#[test]
fn literature_patterns() {
    // ethanol, ethyl acetate, diethyl ether
    check("CCO", &[(0, 3, "t"), (1, 2, "q")]);
    check("CC(=O)OCC", &[(0, 3, "s"), (4, 2, "q"), (5, 3, "t")]);
    check("CCOCC", &[(0, 6, "t"), (1, 4, "q")]);
    // isopropanol, acetone, isopropyl acetate, tert-butanol
    check("CC(C)O", &[(0, 6, "d"), (1, 1, "sept")]);
    check("CC(C)=O", &[(0, 6, "s")]);
    check("CC(=O)OC(C)C", &[(0, 3, "s"), (4, 1, "sept"), (5, 6, "d")]);
    check("CC(C)(C)O", &[(0, 9, "s")]);
    // 1,1-dichloroethane, 1,1,2-trichloroethane
    check("CC(Cl)Cl", &[(0, 3, "d"), (1, 1, "q")]);
    check("ClCC(Cl)Cl", &[(1, 2, "d"), (2, 1, "t")]);
    // propanal and acetaldehyde
    check("CC=O", &[(0, 3, "d"), (1, 1, "q")]);
    check("CCC=O", &[(0, 3, "t"), (1, 2, "qd"), (2, 1, "t")]);
    // cyclohexane, benzene, toluene-like para substitution
    check("C1CCCCC1", &[(0, 12, "s")]);
    check("c1ccccc1", &[(0, 6, "s")]);
    check(
        "COc1ccc([N+](=O)[O-])cc1",
        &[(0, 3, "s"), (3, 2, "d"), (4, 2, "d")],
    );
}

#[test]
fn diastereotopic_groups_are_multiplets() {
    let mol = chematic_smiles::parse("OCC(O)CO").unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    assert!(report.signals.iter().all(|s| s.multiplicity == "m"));
    let ch2 = report.signals.iter().find(|s| s.hydrogens == 4).unwrap();
    assert!(ch2.diastereotopic && ch2.exchangeable_neighbor);
    // Isobutanol's CH2 is not diastereotopic.
    let mol = chematic_smiles::parse("CC(C)CO").unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    assert!(report.signals.iter().all(|s| !s.diastereotopic));
}

#[test]
fn alkene_geometry_sets_the_coupling_kind() {
    for (smiles, kind) in [
        ("Cl/C=C/C(=O)OC", CouplingKind::AlkeneTrans),
        ("Cl/C=C\\C(=O)OC", CouplingKind::AlkeneCis),
        ("ClC=CC(=O)OC", CouplingKind::AlkeneUnspecified),
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let report = predict_h1_splitting(&mol).unwrap();
        let kinds: Vec<_> = report
            .signals
            .iter()
            .flat_map(|s| s.couplings.iter().map(|c| c.kind))
            .collect();
        assert!(kinds.contains(&kind), "{smiles}: {kinds:?}");
    }
}

#[test]
fn large_molecules_are_refused() {
    let mol = chematic_smiles::parse(&"C".repeat(crate::NMR_SHIFT_MAX_ATOMS + 1)).unwrap();
    assert!(predict_h1_splitting(&mol).is_err());
}

#[test]
fn small_couplings_do_not_shape_the_pattern() {
    // Meta partners are listed but the isolated hydrogen stays a singlet.
    let mol = chematic_smiles::parse("Cc1cc(C)cc(C)c1").unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    let aromatic = report.signals.iter().find(|s| s.shift > 6.0).unwrap();
    assert_eq!(aromatic.multiplicity, "s");
    // Two different partners in a five-membered ring stay apart.
    check(
        "Cc1ccc(C=O)o1",
        &[(0, 3, "s"), (2, 1, "d"), (3, 1, "d"), (5, 1, "s")],
    );
}
