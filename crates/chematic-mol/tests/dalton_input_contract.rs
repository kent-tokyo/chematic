use chematic_mol::{parse_dalton_input, write_dalton_input};

#[test]
fn dalton_openbabel_global_and_per_type_bases_preserve_units_and_geometry() {
    let source: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let compound = &source["PC_Compounds"][0];
    let conf = &compound["coords"][0]["conformers"][0];
    for (text, angstrom, factor) in [
        (include_str!("data/dalton-openbabel-ethanol.mol"), true, 1.0),
        (
            include_str!("data/dalton-openbabel-ethanol-atomic.mol"),
            false,
            0.529177210903,
        ),
    ] {
        let record = parse_dalton_input(text).unwrap();
        assert_eq!(record.angstrom, angstrom);
        assert_eq!(record.charge, 0);
        assert_eq!(record.basis.is_some(), angstrom);
        let atoms: Vec<_> = record
            .atom_types
            .iter()
            .flat_map(|g| g.atoms.iter().map(move |a| (g.atomic_number, a)))
            .collect();
        assert_eq!(atoms.len(), 9);
        for (i, (z, atom)) in atoms.iter().enumerate() {
            assert_eq!(
                u64::from(*z),
                compound["atoms"]["element"][i].as_u64().unwrap()
            );
            for (axis, name) in ["x", "y", "z"].iter().enumerate() {
                assert!(
                    (atom.position[axis] * factor - conf[name][i].as_f64().unwrap()).abs() < 2e-7
                );
            }
        }
        assert_eq!(
            parse_dalton_input(&write_dalton_input(&record).unwrap()).unwrap(),
            record
        );
    }
}

#[test]
fn dalton_rejects_data_loss_and_accepts_reordered_header() {
    let source = include_str!("data/dalton-openbabel-ethanol.mol");
    let reordered = source.replace(
        "AtomTypes=3 Charge=0 NoSymmetry Angstrom",
        "Angstrom NoSymmetry AtomTypes=3",
    );
    assert_eq!(parse_dalton_input(&reordered).unwrap().charge, 0);
    for bad in [
        source.replace("NoSymmetry", "Generators=1 X"),
        source.replace("Charge=0 NoSymmetry", "Charge=0 Charge=1 NoSymmetry"),
        source.replace("Charge=8.0 Atoms=1", "Charge=8.1 Atoms=1"),
        format!("{source}EXTRA\n"),
        source.replace("0.299700", "NaN"),
    ] {
        assert!(parse_dalton_input(&bad).is_err(), "accepted: {bad}");
    }
    let point_charge = include_str!("data/dalton-openbabel-ethanol-atomic.mol")
        .replace("Basis=6-31G*", "Basis=pointcharge");
    assert!(parse_dalton_input(&point_charge).is_err());
    let mut doc = parse_dalton_input(source).unwrap();
    doc.atom_types[0].atoms[0].position[0] = 1e-200;
    assert_eq!(
        parse_dalton_input(&write_dalton_input(&doc).unwrap()).unwrap(),
        doc
    );
    doc.comment = "invalid\ninput".into();
    assert!(write_dalton_input(&doc).is_err());
}

#[test]
fn dalton_refuses_unknown_header_words_and_atom_totals_over_the_limit() {
    let source = include_str!("data/dalton-openbabel-ethanol.mol");
    let unknown_word = source.replace("NoSymmetry Angstrom", "NoSymmetry Angstrom Bohr");
    assert!(parse_dalton_input(&unknown_word).is_err());
    // Each type count is in range, but together they exceed 100,000 atoms.
    let oxygens = "O 0.0 0.0 0.0\n".repeat(60_000);
    let two_large_types = source.replace(
        "Charge=8.0 Atoms=1\nO            -1.1712000000    0.2997000000    0.0000000000 \n",
        &format!("Charge=8.0 Atoms=60000\n{oxygens}"),
    );
    assert_ne!(two_large_types, source);
    let two_large_types = two_large_types.replace("Charge=6.0 Atoms=2", "Charge=6.0 Atoms=60000");
    assert!(parse_dalton_input(&two_large_types).is_err());

    let mut record = parse_dalton_input(source).unwrap();
    let atom = record.atom_types[0].atoms[0].clone();
    record.atom_types[0].atoms = vec![atom; 100_001];
    assert!(write_dalton_input(&record).is_err());
}
