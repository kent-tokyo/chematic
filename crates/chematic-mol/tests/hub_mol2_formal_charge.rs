use chematic_core::{AtomIdx, BondOrder};
use chematic_mol::{HubOptions, hub_convert, parse_mol2_record, write_mol2_record};

#[test]
fn hub_encodes_charged_carbon_for_both_unity_readers() {
    for (smiles, charge) in [("[CH3-]", -1), ("[CH3+]", 1)] {
        let output = hub_convert(smiles, "smi", "mol2", &HubOptions::default()).unwrap();
        assert!(output.contains(&format!("AtomExpr {charge}\n")));
        assert!(output.contains(&format!("charge {charge}\n")));
        let parsed = parse_mol2_record(&output).unwrap();
        assert_eq!(parsed.molecule.atom(AtomIdx(0)).charge, charge);
    }
}

#[test]
fn carboxylate_uses_explicit_bond_orders_and_keeps_its_charge() {
    let output = hub_convert("[O-]C=O", "smi", "mol2", &HubOptions::default()).unwrap();
    let parsed = parse_mol2_record(&output).unwrap();
    assert_eq!(parsed.molecule.atom(AtomIdx(0)).charge, -1);
    assert!(output.contains("AtomExpr -1\n"));
    let orders: Vec<_> = parsed.molecule.bonds().map(|(_, b)| b.order).collect();
    assert_eq!(
        orders.iter().filter(|&&o| o == BondOrder::Single).count(),
        2
    );
    assert_eq!(
        orders.iter().filter(|&&o| o == BondOrder::Double).count(),
        1
    );
}

#[test]
fn editing_a_dual_attribute_charge_updates_both_forms() {
    let output = hub_convert("[CH3-]", "smi", "mol2", &HubOptions::default()).unwrap();
    let mut record = parse_mol2_record(&output).unwrap();
    record.molecule.set_charge(AtomIdx(0), 1);
    let updated = write_mol2_record(&record);
    assert!(updated.contains("AtomExpr 1\n"));
    assert!(updated.contains("charge 1\n"));
    assert_eq!(
        parse_mol2_record(&updated)
            .unwrap()
            .molecule
            .atom(AtomIdx(0))
            .charge,
        1
    );
}

#[test]
fn opaque_atomexpr_and_atomexpr_only_are_unchanged() {
    let output = hub_convert("[CH3-]", "smi", "mol2", &HubOptions::default()).unwrap();
    let input = output.replace("AtomExpr -1\ncharge -1", "AtomExpr H>0\ncharge -1");
    let mut record = parse_mol2_record(&input).unwrap();
    record.molecule.set_charge(AtomIdx(0), 1);
    let updated = write_mol2_record(&record);
    assert!(updated.contains("AtomExpr H>0\n"));
    assert!(updated.contains("charge 1\n"));
    let input = output.replace("1 2\nAtomExpr -1\ncharge -1", "1 1\nAtomExpr -1");
    let record = parse_mol2_record(&input).unwrap();
    assert!(write_mol2_record(&record).contains("AtomExpr -1\n"));
}
