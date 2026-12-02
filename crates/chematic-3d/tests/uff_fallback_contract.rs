use chematic_3d::{
    dg::generate_coords,
    minimize::{ForceFieldBridgeError, ForceFieldPolicy, MinimizeConfig, minimize_with_policy},
};

#[test]
fn unsupported_mmff_selenium_uses_uff_and_reports_reason() {
    let mol = chematic_smiles::parse("C[Se]C").unwrap();
    let result = minimize_with_policy(
        &mol,
        generate_coords(&mol),
        ForceFieldPolicy::Mmff94WithUffFallback,
        &MinimizeConfig::default(),
    )
    .unwrap();
    assert_eq!(
        result.requested_force_field,
        ForceFieldPolicy::Mmff94WithUffFallback
    );
    assert_eq!(result.actual_force_field_used, ForceFieldPolicy::UffOnly);
    assert!(matches!(
        result.fallback_reason,
        Some(ForceFieldBridgeError::UnsupportedAtomType(_))
    ));
    assert!(result.coords.is_finite());
    assert!(result.energy_after.total().is_finite());
}

#[test]
fn single_atoms_and_query_bonds_are_minimized_without_panicking() {
    use chematic_3d::minimize::{minimize, minimize_dreiding, minimize_mmff94};
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

    let argon = chematic_smiles::parse("[Ar]").unwrap();
    let coords = generate_coords(&argon);
    for minimized in [
        minimize(&argon, coords.clone()),
        minimize_dreiding(&argon, coords.clone()),
        minimize_mmff94(&argon, coords.clone()),
    ] {
        assert_eq!(minimized.points, coords.points);
    }
    let dreiding = minimize_with_policy(
        &argon,
        coords.clone(),
        ForceFieldPolicy::Dreiding,
        &MinimizeConfig::default(),
    )
    .unwrap();
    assert_eq!(dreiding.coords.points, coords.points);
    assert_eq!(dreiding.actual_force_field_used, ForceFieldPolicy::Dreiding);

    // Query bond orders fall back to generic single/aromatic lengths, and the
    // sp centre of an alkyne targets a linear angle.
    for order in [
        BondOrder::QuerySingleOrDouble,
        BondOrder::QuerySingleOrAromatic,
        BondOrder::QueryDoubleOrAromatic,
    ] {
        let mut builder = MoleculeBuilder::new();
        let a = builder.add_atom(Atom::new(Element::C));
        let b = builder.add_atom(Atom::new(Element::C));
        let c = builder.add_atom(Atom::new(Element::C));
        builder.add_bond(a, b, order).unwrap();
        builder.add_bond(b, c, BondOrder::Single).unwrap();
        let mol = builder.build();
        assert!(minimize(&mol, generate_coords(&mol)).is_finite());
    }
    let propyne = chematic_smiles::parse("CC#C").unwrap();
    assert!(minimize(&propyne, generate_coords(&propyne)).is_finite());
}
