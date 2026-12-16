//! Refusal paths of the BigSMILES reader and writer.
use chematic_core::AtomIdx;
use chematic_core::annotated::{AnnotatedMolecule, SGroup};
use chematic_mol::{BigSmilesError, parse_bigsmiles, read_bigsmiles, write_bigsmiles};

fn sru(smiles: &str, atoms: &[u32]) -> AnnotatedMolecule {
    let mut doc = AnnotatedMolecule::new(chematic_smiles::parse(smiles).unwrap(), 0);
    doc.add_sgroup(SGroup {
        kind: "SRU".into(),
        atoms: atoms.iter().map(|&a| AtomIdx(a)).collect(),
        bonds: Vec::new(),
        parent: None,
        fields: vec![("CONNECT".into(), "HT".into())],
    })
    .unwrap();
    doc
}

#[test]
fn reader_refusals_name_the_problem() {
    for (text, needle) in [
        ("{[$]CC[$]}}", "unbalanced"),
        ("{[$]CC[$];[$]C;[$]O}", "more than one ';'"),
        ("{[$]CC[$],}", "empty repeat unit"),
        ("{[$]C[]C[$]}", "'[]' inside"),
        ("{[$]C(;)C[$]}", "unexpected"),
        ("{[$123]CC[$]}", "linear units have 2"),
        ("{[$]C(C[$]}", "is not SMILES"),
        ("{[$]CC[$]C}", "exactly one atom"),
        ("{[$]CC[$];[$][H]}", "end groups inside"),
        ("{[$]C[CH2:950]C[$]}", "reserved"),
        ("{[$]C[C@H](F)C[$]C}", "exactly one atom"),
        ("{[$]C[$1]}", "do not bond"),
        ("{[$]CC[$]", "no stochastic object"),
        ("{[$]C[$]}{[$]C[$]}", "more than one stochastic"),
    ] {
        let e = read_bigsmiles(text)
            .err()
            .unwrap_or_else(|| panic!("{text} accepted"));
        assert!(e.to_string().contains(needle), "{text}: {e}");
    }
    assert!(matches!(
        read_bigsmiles("{[$]C(=[$])C}"),
        Err(BigSmilesError::Unsupported(_))
    ));
}

#[test]
fn to_text_keeps_empty_terminals_end_groups_and_indices() {
    for text in [
        "{[][$]CC[$][]}",
        "{[$]CC[$],[$]CC(C)[$];[$][H]}",
        "{[>1][<1]CC[>1][<1]}",
    ] {
        assert_eq!(parse_bigsmiles(text).unwrap().to_text(), text);
    }
    let indexed = read_bigsmiles("{[>1][<1]CC(C)[>1][<1]}").unwrap();
    assert_eq!(indexed.sgroups()[0].atoms.len(), 3);
}

#[test]
fn writer_refusals_name_the_problem() {
    let plain = AnnotatedMolecule::new(chematic_smiles::parse("CC").unwrap(), 0);
    for (doc, needle) in [
        (plain, "needs one SRU S-group"),
        (sru("CCCC", &[0]), "crossing bonds (linear"),
        (sru("C=CC=C", &[1, 2]), "other than single"),
        (sru("C[C@H](F)CCC", &[3, 4]), "stereo"),
        (sru("C1CCCC1", &[0, 1]), "connected"),
        (sru("CCCC.O", &[1, 2]), "outside the polymer"),
        (sru("C[CH2:950]CC", &[1, 2]), "reserved"),
        (sru("CC.CC", &[1, 2]), "disconnected"),
    ] {
        let e = write_bigsmiles(&doc)
            .err()
            .unwrap_or_else(|| panic!("{needle}: accepted"));
        assert!(e.to_string().contains(needle), "{needle}: {e}");
    }
}

#[test]
fn writer_end_groups_with_brackets_and_halogens() {
    for text in [
        "Cl{[$]CC[$]}Br",
        "[2H]C([2H])([2H]){[>][<]CC(C)[>][<]}[Si](C)(C)C",
        "C[Si](C)(C){[$]CC[$]}[NH3+]",
    ] {
        let doc = read_bigsmiles(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        let written = write_bigsmiles(&doc).unwrap();
        let back = read_bigsmiles(&written).unwrap_or_else(|e| panic!("{written}: {e}"));
        assert_eq!(
            chematic_smiles::canonical_smiles(doc.molecule()),
            chematic_smiles::canonical_smiles(back.molecule()),
            "{text} -> {written}"
        );
    }
}

fn with_groups(smiles: &str, groups: Vec<SGroup>) -> AnnotatedMolecule {
    let mut doc = AnnotatedMolecule::new(chematic_smiles::parse(smiles).unwrap(), 0);
    for g in groups {
        doc.add_sgroup(g).unwrap();
    }
    doc
}

fn group(kind: &str, atoms: &[u32], parent: Option<usize>, fields: &[(&str, &str)]) -> SGroup {
    SGroup {
        kind: kind.into(),
        atoms: atoms.iter().map(|&a| AtomIdx(a)).collect(),
        bonds: Vec::new(),
        parent,
        fields: fields
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect(),
    }
}

#[test]
fn copolymer_reader_and_writer_refusals() {
    for (text, needle) in [
        ("{[<]CC[>],[$]CC(C)[$]}", "cannot bond to the preceding"),
        ("{[$]CC[$],[$]C[$]C[$]}", "linear units have 2"),
        ("{[$]CC[$],[$]CO;[$]O}", "end groups inside"),
    ] {
        let e = read_bigsmiles(text)
            .err()
            .unwrap_or_else(|| panic!("{text} accepted"));
        assert!(e.to_string().contains(needle), "{text}: {e}");
    }
    let ht = [("CONNECT", "HT")];
    let eu = [("CONNECT", "EU")];
    for (doc, needle) in [
        (
            with_groups(
                "*CCCC(C)*",
                vec![
                    group("COP", &[1, 2, 3, 4, 5], None, &[("SUBTYPE", "ALT")]),
                    group("SRU", &[1, 2], Some(0), &ht),
                    group("SRU", &[3, 4, 5], Some(0), &ht),
                ],
            ),
            "ALT copolymer",
        ),
        (
            with_groups(
                "*CCCC(C)*",
                vec![
                    group("COP", &[1, 2, 3, 4, 5], None, &[]),
                    group("SRU", &[1, 2], Some(0), &eu),
                    group("SRU", &[3, 4, 5], Some(0), &ht),
                ],
            ),
            "different CONNECT",
        ),
        (
            with_groups(
                "*CCCC(C)*",
                vec![
                    group("COP", &[1, 2, 3, 4, 5], None, &[]),
                    group("SRU", &[1, 2], Some(0), &ht),
                    group("SRU", &[3, 4], Some(0), &ht),
                ],
            ),
            "split its atoms",
        ),
        (
            with_groups(
                "*CCCC(C)*",
                vec![
                    group("COP", &[1, 2, 3, 4, 5], None, &[]),
                    group("SRU", &[1, 2], Some(0), &ht),
                    group("SRU", &[3, 4, 5], None, &ht),
                ],
            ),
            "one COP with child SRUs",
        ),
        (
            with_groups(
                "*CC(CC*)C",
                vec![
                    group("COP", &[1, 2, 3, 4, 5], None, &[]),
                    group("SRU", &[1, 2, 5], Some(0), &ht),
                    group("SRU", &[3, 4], Some(0), &ht),
                ],
            ),
            "crossing bonds",
        ),
    ] {
        let e = write_bigsmiles(&doc)
            .err()
            .unwrap_or_else(|| panic!("{needle}: accepted"));
        assert!(e.to_string().contains(needle), "{needle}: {e}");
    }
}
