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
    // Two hydrogens that see only each other, meta, are doublets.
    let mol = chematic_smiles::parse("Cc1cc(Cl)c(C)c(C)c1").unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    let aromatic: Vec<_> = report.signals.iter().filter(|s| s.shift > 6.0).collect();
    assert_eq!(aromatic.len(), 2);
    assert!(aromatic.iter().all(|s| s.multiplicity == "d"));
    // Two different partners in a five-membered ring stay apart.
    check(
        "Cc1ccc(C=O)o1",
        &[(0, 3, "s"), (2, 1, "d"), (3, 1, "d"), (5, 1, "s")],
    );
}

/// Kinds of coupling in `smiles`, sorted by name and without repeats.
fn coupling_codes(smiles: &str) -> Vec<&'static str> {
    let mol = chematic_smiles::parse(smiles).unwrap();
    let report = predict_h1_splitting(&mol).unwrap();
    let mut codes = Vec::new();
    for coupling in report.signals.iter().flat_map(|s| &s.couplings) {
        assert_eq!(coupling.kind.j_range(), (coupling.j_min, coupling.j_max));
        assert!(coupling.j_min < coupling.j_max, "{smiles}: {coupling:?}");
        codes.push(coupling.kind.code());
    }
    codes.sort_unstable();
    codes.dedup();
    codes
}

#[test]
fn every_coupling_kind_is_found_and_named() {
    for (smiles, expected) in [
        ("CCO", &["vicinal"][..]),
        ("OC1CCCCC1", &["vicinal_ring"]),
        ("CC=O", &["aldehyde_sp3"]),
        ("C=CCl", &["alkene_unspecified", "geminal"]),
        ("C/C=C/Cl", &["alkene_trans", "vicinal_sp2"]),
        ("C/C=C\\Cl", &["alkene_cis", "vicinal_sp2"]),
        ("C=CC=O", &["aldehyde_sp2", "alkene_unspecified", "geminal"]),
        ("C=CC=CCl", &["alkene_unspecified", "diene", "geminal"]),
        ("Cc1ccccc1", &["meta", "ortho"]),
        ("c1ccncc1", &["meta", "ortho", "ortho_hetero"]),
        ("Cc1ccco1", &["aromatic_five"]),
        // Nothing couples across the triple bond.
        ("CC#C", &[]),
    ] {
        assert_eq!(coupling_codes(smiles), expected, "{smiles}");
    }
}

#[test]
fn terminal_alkene_hydrogens_differ_only_when_the_other_end_does() {
    for (smiles, expected) in [("C=CCl", true), ("C=C(C)C", false), ("C=C", false)] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let report = predict_h1_splitting(&mol).unwrap();
        let ch2 = report
            .signals
            .iter()
            .find(|s| s.atoms.contains(&AtomIdx(0)))
            .unwrap();
        assert_eq!(ch2.diastereotopic, expected, "{smiles}");
    }
    // The hydrogens of formaldehyde are equivalent.
    let mol = chematic_smiles::parse("C=O").unwrap();
    assert!(!context_of(&mol).diastereotopic(0));
}

#[test]
fn patterns_beyond_the_named_ones_are_multiplets() {
    // Nine equivalent partners, and six together with an aldehyde hydrogen.
    check("CC(C)C", &[(0, 9, "d"), (1, 1, "m")]);
    check("CC(C)C=O", &[(0, 6, "d"), (1, 1, "m"), (3, 1, "d")]);
}
