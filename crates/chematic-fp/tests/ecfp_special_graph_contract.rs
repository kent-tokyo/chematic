use chematic_core::{
    Atom, AtomIdx, BondOrder, Chirality, Element, MoleculeBuilder, SquarePlanarPermutation,
};
use chematic_fp::{EcfpConfig, ecfp};

#[test]
fn ecfp_distinguishes_special_bond_orders() {
    let orders = [
        BondOrder::Single,
        BondOrder::Quadruple,
        BondOrder::Zero,
        BondOrder::QueryAny,
        BondOrder::QuerySingleOrDouble,
        BondOrder::QuerySingleOrAromatic,
        BondOrder::QueryDoubleOrAromatic,
    ];
    let config = EcfpConfig {
        radius: 1,
        ..Default::default()
    };
    let fingerprints: Vec<_> = orders
        .iter()
        .map(|&order| {
            let mut builder = MoleculeBuilder::new();
            builder.add_atom(Atom::new(Element::C));
            builder.add_atom(Atom::new(Element::N));
            builder.add_bond(AtomIdx(0), AtomIdx(1), order).unwrap();
            ecfp(&builder.build(), &config)
        })
        .collect();
    for i in 0..orders.len() {
        for j in i + 1..orders.len() {
            assert_ne!(
                fingerprints[i], fingerprints[j],
                "{:?} vs {:?}",
                orders[i], orders[j]
            );
        }
    }
}

#[test]
fn ecfp_stereo_flag_controls_non_tetrahedral_tags() {
    let tags = [
        Chirality::None,
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
        Chirality::SquarePlanarUnnumbered,
        Chirality::TrigonalBipyramidal(1),
        Chirality::Octahedral(1),
    ];
    let mut fingerprints = Vec::new();
    let mut ignored = Vec::new();
    for tag in tags {
        let mut atom = Atom::new(Element::P);
        atom.chirality = tag;
        let mut builder = MoleculeBuilder::new();
        builder.add_atom(atom);
        let molecule = builder.build();
        fingerprints.push(ecfp(
            &molecule,
            &EcfpConfig {
                radius: 0,
                use_chirality: true,
                ..Default::default()
            },
        ));
        ignored.push(ecfp(
            &molecule,
            &EcfpConfig {
                radius: 0,
                use_chirality: false,
                ..Default::default()
            },
        ));
    }
    for fp in &ignored {
        assert_eq!(fp, &ignored[0]);
    }
    for i in 0..fingerprints.len() {
        for j in i + 1..fingerprints.len() {
            assert_ne!(fingerprints[i], fingerprints[j]);
        }
    }
}

#[test]
fn metal_first_ferrocene_bonds_are_refused_before_morgan_hashing() {
    // Fe opens every closure, so each Fe-C bond starts at the metal and the
    // RDKit-parity dative rewrite (from the carbanion side) does not apply.
    let ferrocene = chematic_smiles::parse(
        "[Fe+2]123456789%10.[CH-]1%11C2=C3C4=C5%11.[CH-]6%12C7=C8C9=C%10%12",
    )
    .unwrap();
    assert!(matches!(
        chematic_fp::prepare_rdkit_morgan_ecfp4(&ferrocene),
        Err(
            chematic_fp::RdkitMorganError::UnsupportedCoordinationSanitization {
                atomic_number: 26,
                degree: 10,
                ..
            }
        )
    ));
    // A single pre-existing dative bond must not mask a second unresolved
    // metal-first bond that still needs RDKit sanitization.
    let mut partial = ferrocene.clone();
    let iron = partial
        .atoms()
        .find(|(_, atom)| atom.element.atomic_number() == 26)
        .unwrap()
        .0;
    let (donor, bond) = partial
        .neighbors(iron)
        .find(|(atom, _)| partial.atom(*atom).charge < 0)
        .unwrap();
    let mut reversed = ferrocene.clone();
    reversed.set_dative_bond(bond, iron);
    assert!(matches!(
        chematic_fp::prepare_rdkit_morgan_ecfp4(&reversed),
        Err(chematic_fp::RdkitMorganError::UnsupportedCoordinationSanitization { .. })
    ));
    partial.set_dative_bond(bond, donor);
    assert!(matches!(
        chematic_fp::prepare_rdkit_morgan_ecfp4(&partial),
        Err(chematic_fp::RdkitMorganError::UnsupportedCoordinationSanitization { .. })
    ));
    // Carbanion-first bonds are rewritten as dative and stay in profile.
    let rewritten = chematic_smiles::parse(
        "[CH-]16C2=C3C4=C51.[CH-]7%11C8=C9C%10=C%12%11.[Fe+2]23456789%10%12",
    )
    .unwrap();
    assert!(chematic_fp::prepare_rdkit_morgan_ecfp4(&rewritten).is_ok());
}
