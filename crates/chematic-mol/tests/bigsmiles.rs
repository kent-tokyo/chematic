use chematic_core::{AtomIdx, BondIdx};
use chematic_mol::{
    BigSmilesError, DescriptorKind, parse_bigsmiles, read_bigsmiles, write_bigsmiles,
};

fn canon(doc: &chematic_core::annotated::AnnotatedMolecule) -> String {
    chematic_smiles::canonical_smiles(doc.molecule())
}

#[test]
fn parses_terminals_units_and_end_groups() {
    let b = parse_bigsmiles("CC{[>][<]CC(C)[>][<]}CC(C)=C").unwrap();
    assert_eq!(b.prefix, "CC");
    assert_eq!(b.suffix, "CC(C)=C");
    assert_eq!(b.repeat_units, ["[<]CC(C)[>]"]);
    assert_eq!(b.left_terminal.unwrap().unwrap().kind, DescriptorKind::Tail);
    assert_eq!(
        b.right_terminal.unwrap().unwrap().kind,
        DescriptorKind::Head
    );
    assert_eq!(b.to_text(), "CC{[>][<]CC(C)[>][<]}CC(C)=C");

    let cop = parse_bigsmiles("{[$]CC[$],[$]CC(C)[$];[$][H]}").unwrap();
    assert_eq!(cop.repeat_units.len(), 2);
    assert_eq!(cop.end_groups, ["[$][H]"]);
    assert!(cop.left_terminal.is_none() && cop.right_terminal.is_none());
    assert!(matches!(
        cop.to_annotated(),
        Err(BigSmilesError::Unsupported(_))
    ));

    let empty = parse_bigsmiles("{[][$]CC[$][]}").unwrap();
    assert_eq!(empty.left_terminal, Some(None));
    assert_eq!(empty.right_terminal, Some(None));
}

#[test]
fn homopolymer_becomes_one_sru() {
    // Polypropylene with end groups.
    let doc = read_bigsmiles("CC{[>][<]CC(C)[>][<]}CC(C)=C").unwrap();
    assert_eq!(
        canon(&doc),
        chematic_smiles::canonical_smiles(&chematic_smiles::parse("CCCC(C)CC(C)=C").unwrap())
    );
    let g = &doc.sgroups()[0];
    assert_eq!(g.kind, "SRU");
    assert_eq!(g.atoms, [AtomIdx(2), AtomIdx(3), AtomIdx(4)]);
    assert_eq!(g.bonds.len(), 2);
    assert!(g.fields.contains(&("CONNECT".into(), "HT".into())));

    // No end groups: star atoms, like CXSMILES `*CC(*)C |Sg:n:1,2::ht|`.
    let pe = read_bigsmiles("{[$]CC[$]}").unwrap();
    assert_eq!(pe.molecule().atom_count(), 4);
    assert_eq!(pe.molecule().atoms().filter(|(_, a)| a.wildcard).count(), 2);
    assert!(
        pe.sgroups()[0]
            .fields
            .contains(&("CONNECT".into(), "EU".into()))
    );
    let _ = BondIdx(0);
}

#[test]
fn round_trips_through_the_writer() {
    for text in [
        "{[$]CC[$]}",
        "{[>][<]CC(C)[>][<]}",
        "CC{[>][<]CC(C)[>][<]}CC(C)=C",
        "OCC{[>][<]OCC[>][<]}O",
        "{[>][<]CC(c1ccccc1)[>][<]}",
        "C{[$]CC(Cl)[$]}C",
        "{[>][<]C(=O)CCCCC(=O)NCCCCCCN[>][<]}",
        "CC(C)(C){[>][<]CC(C(=O)OC)(C)[>][<]}[H]",
        "C1CCCCC1{[>][<]OC(=O)c1ccc(cc1)C(=O)OCC[>][<]}O",
    ] {
        let doc = read_bigsmiles(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        let written = write_bigsmiles(&doc).unwrap_or_else(|e| panic!("{text}: {e}"));
        let back = read_bigsmiles(&written).unwrap_or_else(|e| panic!("{text} -> {written}: {e}"));
        assert_eq!(canon(&doc), canon(&back), "{text} -> {written}");
        assert_eq!(
            doc.sgroups()[0].atoms.len(),
            back.sgroups()[0].atoms.len(),
            "{text} -> {written}"
        );
    }
}

#[test]
fn refuses_what_it_cannot_represent() {
    for text in [
        "{[$]CC[$]}{[$]OCC[$]}",
        "{[$]C{[$]CC[$]}C[$]}",
        "{[$]C[$]C[$]}",
        "{[$]CC[>]}",
        "{[$]=CC=[$]}",
        "F[C@H](Cl){[$]CC[$]}",
        "{[$]CC[$]}[C@@H](F)Cl",
        "{[[<]>]CC[>]}",
        "C[*:950]{[$]CC[$]}",
    ] {
        let r = read_bigsmiles(text);
        assert!(
            r.is_err(),
            "{text} should be refused, got {:?}",
            r.map(|d| canon(&d))
        );
    }
    assert!(matches!(
        parse_bigsmiles("CCO"),
        Err(BigSmilesError::Syntax(_))
    ));
    assert!(matches!(
        parse_bigsmiles("{CC}"),
        Err(BigSmilesError::Syntax(_))
    ));
}

#[test]
fn writer_output_is_readable_bigsmiles() {
    let cases = [
        ("{[$]CC[$]}", "{[$]CC[$]}"),
        (
            "CC{[>][<]CC(C)[>][<]}CC(C)=C",
            "C(C){[>][<]CC(C)[>][<]}CC(C)=C",
        ),
    ];
    for (input, expected) in cases {
        let doc = read_bigsmiles(input).unwrap();
        assert_eq!(write_bigsmiles(&doc).unwrap(), expected);
    }
}

/// MOL blocks written by RDKit 2026.09.3 from CXSMILES `Sg:n` polymers.
#[test]
fn writes_rdkit_sru_mol_blocks() {
    let read = |text: &str| chematic_mol::annotated_io::read_annotated_mol(text, 0).unwrap();
    let doc = read(include_str!("fixtures/rdkit_sru_v2000.mol"));
    let text = write_bigsmiles(&doc).unwrap();
    let back = read_bigsmiles(&text).unwrap();
    assert_eq!(canon(&doc), canon(&back), "{text}");
    assert_eq!(back.sgroups()[0].atoms.len(), 3, "{text}");

    let doc = read(include_str!("fixtures/rdkit_sru_star_v3000.mol"));
    let text = write_bigsmiles(&doc).unwrap();
    // The `XBHEAD` bond (star - CH2) is the head: `[<]` on the CH2.
    assert_eq!(text, "{[<]CC([>])C1=CC=CC=C1}");
    let back = read_bigsmiles(&text).unwrap();
    assert_eq!(back.sgroups()[0].atoms.len(), 8);
}

#[test]
fn copolymer_becomes_cop_with_child_srus() {
    // Ethylene-propylene random copolymer with end groups.
    let doc = read_bigsmiles("CC{[$]CC[$],[$]CC(C)[$]}CO").unwrap();
    assert_eq!(
        canon(&doc),
        chematic_smiles::canonical_smiles(&chematic_smiles::parse("CCCCCC(C)CO").unwrap())
    );
    let groups = doc.sgroups();
    assert_eq!(groups.len(), 3);
    assert_eq!(groups[0].kind, "COP");
    assert!(groups[0].fields.contains(&("SUBTYPE".into(), "RAN".into())));
    assert_eq!(groups[0].atoms.len(), 5);
    assert_eq!(groups[0].bonds.len(), 2);
    for (g, n) in groups[1..].iter().zip([2, 3]) {
        assert_eq!(g.kind, "SRU");
        assert_eq!(g.parent, Some(0));
        assert_eq!(g.atoms.len(), n);
        assert_eq!(g.bonds.len(), 2);
        assert!(g.fields.contains(&("CONNECT".into(), "EU".into())));
    }
    // The shared bond between the two units is a crossing bond of both.
    assert_eq!(groups[1].bonds[1], groups[2].bonds[0]);
}

#[test]
fn copolymers_round_trip_through_the_writer() {
    for text in [
        "{[$]CC[$],[$]CC(C)[$]}",
        "{[$]CC[$],[$]CC(C)[$],[$]CC(c1ccccc1)[$]}",
        "CC{[>][<]CC(C)[>],[<]CC(Cl)[>][<]}O",
        "{[<]C(=O)CCCCC(=O)[>],[<]NCCCCCCN[>]}",
        "{[>][<]CC(C(=O)OC)(C)[>],[<]CC(c1ccccc1)[>][<]}",
        "OC{[$]CC[$],[$]C(F)(F)C(F)(F)[$]}C",
    ] {
        let doc = read_bigsmiles(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        let written = write_bigsmiles(&doc).unwrap_or_else(|e| panic!("{text}: {e}"));
        let back = read_bigsmiles(&written).unwrap_or_else(|e| panic!("{text} -> {written}: {e}"));
        assert_eq!(canon(&doc), canon(&back), "{text} -> {written}");
        let sizes = |d: &chematic_core::annotated::AnnotatedMolecule| {
            d.sgroups()
                .iter()
                .map(|g| (g.kind.clone(), g.atoms.len(), g.parent))
                .collect::<Vec<_>>()
        };
        assert_eq!(sizes(&doc), sizes(&back), "{text} -> {written}");
    }
}

#[test]
fn head_tail_units_are_oriented_by_their_neighbours() {
    // The second unit is written tail-first; it is flipped to bond head to
    // the first unit's tail.
    let doc = read_bigsmiles("{[<]CC(C)[>],[>]CC(Cl)[<]}").unwrap();
    let written = write_bigsmiles(&doc).unwrap();
    assert_eq!(
        written.matches("[<]").count(),
        2 + written.matches("[>][<]").count()
    );
    let back = read_bigsmiles(&written).unwrap();
    assert_eq!(canon(&doc), canon(&back));
}
