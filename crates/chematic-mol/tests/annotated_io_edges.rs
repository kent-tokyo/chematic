//! Edge cases of `chematic_mol::annotated_io`: refusal of malformed S-group
//! lines, documents without file provenance (no coordinates, 3D, several
//! conformers, ad-hoc properties) and references an edit removed.

use chematic_core::annotated::{AnnotatedMolecule, Conformer, SGroup, SGroupIndexField};
use chematic_core::{AtomIdx, BondIdx};
use chematic_mol::MolFormat;
use chematic_mol::annotated_io::{
    AnnotatedIoError, Omission, read_annotated_cdxml, read_annotated_mol, read_annotated_sdf,
    write_annotated_cdxml, write_annotated_mol, write_annotated_sdf,
};

const V2000: &str = include_str!("fixtures/annotated/sgroups_v2000.mol");
const V3000: &str = include_str!("fixtures/annotated/sgroups_v3000.mol");

fn with(base: &str, from: &str, to: &str) -> String {
    assert!(base.contains(from), "fixture lacks {from:?}");
    base.replacen(from, to, 1)
}

fn refused(text: &str) -> String {
    match read_annotated_mol(text, 0) {
        Err(e) => {
            let shown = e.to_string();
            assert!(!shown.is_empty());
            let _: &dyn std::error::Error = &e;
            shown
        }
        Ok(doc) => panic!("accepted: {:?}", doc.sgroups()),
    }
}

#[test]
fn malformed_v2000_sgroup_lines_are_refused_with_their_line() {
    let cases = [
        ("M  STY  4   1 SUP", "M  STY  4   1 SUP   2"),
        ("M  STY  4   1 SUP   2 SRU", "M  STY  4   1 SUP   1 SRU"),
        ("M  SCN  1   2 HT ", "M  SCN  1   2"),
        ("M  SAL   3  1   1", "M  SAL   3"),
        ("M  SAL   3  1   1", "M  SAL   3  1   0"),
        ("M  SBL   2  1   6", "M  SBL   2  1   0"),
        ("M  SAL   3  1   1", "M  SAL   9  1   1"),
        ("M  SAL   3  1   1", "M  SAL   x  1   1"),
        ("-2.0000   -1.0000   -0.5000", "-2.0000"),
        ("M  SBV   1   3    0.5000   -0.3000", "M  SBV   1   3"),
        ("M  SBV   1   3", "M  SBV   1   0"),
        ("M  SPA   4  1   1", "M  SPA   4  1   0"),
    ];
    for (from, to) in cases {
        let shown = refused(&with(V2000, from, to));
        assert!(shown.contains("line"), "{to}: {shown}");
    }
}

#[test]
fn malformed_v3000_sgroup_lines_are_refused() {
    let cases = [
        (
            "M  V30 3 DAT 3 ATOMS=(1 10) PARENT=1 FIELDNAME=note -\nM  V30 FIELDDATA=\"two words\"",
            "M  V30 3 DAT",
        ),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(1 10) PARENT=9"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(1 10) PARENT=x"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(2 10) PARENT=1"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(1 x) PARENT=1"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=1 PARENT=1"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(1 99) PARENT=1"),
        ("ATOMS=(1 10) PARENT=1", "ATOMS=(1 10) NOVALUE"),
        ("M  V30 3 DAT 3", "M  V30 1 DAT 3"),
        ("M  V30 3 DAT 3", "M  V30 x DAT 3"),
        ("SAP=(3 20 10 1)", "SAP=(2 20 10)"),
        ("CSTATE=(4 1 0.5 0 0)", "CSTATE=(2 1 0.5)"),
        ("XBONDS=(1 1)", "XBONDS=(1 99)"),
    ];
    for (from, to) in cases {
        refused(&with(V3000, from, to));
    }
}

#[test]
fn every_error_and_omission_has_a_message() {
    let mol = refused("not a molfile");
    assert!(!mol.contains("S-group"));
    let cdxml = read_annotated_cdxml(
        r#"<CDXML><page><fragment><n id="1" p="0 0"/><b B="1" E="7"/></fragment></page></CDXML>"#,
    )
    .unwrap_err();
    assert!(matches!(cdxml, AnnotatedIoError::Cdxml(_)), "{cdxml}");
    let omissions = [
        (Omission::Conformer(1), "conformer 1"),
        (Omission::SGroup(2), "sgroup 2"),
        (
            Omission::SGroupField {
                sgroup: 0,
                key: "K".into(),
            },
            "sgroup 0 field K",
        ),
        (
            Omission::RemovedReference {
                sgroup: 1,
                key: "SAP".into(),
            },
            "sgroup 1 removed reference SAP",
        ),
        (Omission::AtomProperty("a".into()), "atom property a"),
        (Omission::BondProperty("b".into()), "bond property b"),
        (Omission::Property("p".into()), "property p"),
    ];
    for (o, text) in omissions {
        assert_eq!(o.to_string(), text);
    }
}

fn bare(doc: &AnnotatedMolecule) -> AnnotatedMolecule {
    AnnotatedMolecule::new(doc.molecule().clone(), 0)
}

#[test]
fn documents_without_file_provenance_are_written_and_reported() {
    let read = read_annotated_mol(V2000, 0).unwrap();
    let n = read.molecule().atom_count();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        // No conformer: V2000 lays the molecule out, V3000 writes zeros.
        let plain = bare(&read);
        let out = write_annotated_mol(&plain, format).unwrap();
        assert!(out.omitted.is_empty(), "{:?}", out.omitted);
        assert_eq!(
            read_annotated_mol(&out.text, 0)
                .unwrap()
                .molecule()
                .atom_count(),
            n
        );

        // A 3D conformer, a second conformer and ad-hoc properties.
        let mut doc = bare(&read);
        let points: Vec<[f64; 3]> = (0..n).map(|i| [i as f64, 0.5, i as f64 * 0.25]).collect();
        doc.add_conformer(Conformer {
            is_3d: true,
            points: points.clone(),
        })
        .unwrap();
        doc.add_conformer(Conformer {
            is_3d: false,
            points,
        })
        .unwrap();
        doc.set_atom_property(AtomIdx(0), "tag", "x");
        doc.set_atom_property(AtomIdx(1), "tag", "y");
        doc.set_bond_property(BondIdx(0), "bt", "z");
        let out = write_annotated_mol(&doc, format).unwrap();
        for o in [
            Omission::Conformer(1),
            Omission::AtomProperty("tag".into()),
            Omission::BondProperty("bt".into()),
        ] {
            assert!(out.omitted.contains(&o), "{format:?}: {:?}", out.omitted);
        }
        let back = read_annotated_mol(&out.text, 0).unwrap();
        assert!(back.conformers()[0].is_3d);
        assert!((back.conformers()[0].points[2][2] - 0.5).abs() < 1e-3);

        let cdxml = write_annotated_cdxml(&doc);
        assert!(cdxml.omitted.contains(&Omission::Conformer(0)));
    }
}

#[test]
fn hand_built_sgroup_fields_round_trip_or_are_reported() {
    let read = read_annotated_mol(V2000, 0).unwrap();
    let mut doc = bare(&read);
    let fields = |pairs: &[(&str, &str)]| -> Vec<(String, String)> {
        pairs
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect()
    };
    doc.add_sgroup(SGroup {
        kind: "GEN".into(),
        atoms: vec![AtomIdx(0), AtomIdx(1)],
        bonds: vec![BondIdx(0)],
        parent: None,
        fields: fields(&[
            ("BRKTYP", "SQUARE"),
            ("ESTATE", "E"),
            ("CLASS", "AA"),
            ("BRKXYZ", "(9 1 2 0 3 4 0 0 0 0)"),
            ("BRKXYZ", "(3 1 2 0)"),
            ("V2000:SXX", "vendor"),
            ("V2000:TOOLONG", "x"),
            ("UNKNOWN", "u"),
        ]),
    })
    .unwrap();
    let long = "d".repeat(150);
    doc.add_sgroup(SGroup {
        kind: "DAT".into(),
        atoms: vec![AtomIdx(2)],
        bonds: Vec::new(),
        parent: Some(0),
        fields: fields(&[("FIELDNAME", "long"), ("FIELDDATA", &long)]),
    })
    .unwrap();
    doc.add_sgroup(SGroup {
        kind: "DAT".into(),
        atoms: vec![AtomIdx(3)],
        bonds: Vec::new(),
        parent: None,
        fields: fields(&[("FIELDNAME", "empty"), ("FIELDDATA", "")]),
    })
    .unwrap();
    let index =
        |key: &str, atoms: Vec<Option<AtomIdx>>, bonds: Vec<Option<BondIdx>>, text: &str| {
            SGroupIndexField {
                key: key.into(),
                atoms,
                bonds,
                text: text.into(),
            }
        };
    for f in [
        index(
            "XBCORR",
            Vec::new(),
            vec![Some(BondIdx(0)), Some(BondIdx(1))],
            "",
        ),
        index("CSTATE", Vec::new(), vec![Some(BondIdx(0))], "not a vector"),
        index("CBONDS", Vec::new(), vec![Some(BondIdx(0))], ""),
        index("XBHEAD", Vec::new(), vec![Some(BondIdx(1))], ""),
        index("PATOMS", vec![Some(AtomIdx(0))], Vec::new(), ""),
        index("ODD", vec![Some(AtomIdx(0))], Vec::new(), ""),
    ] {
        doc.add_sgroup_index_field(0, f).unwrap();
    }

    let v2 = write_annotated_mol(&doc, MolFormat::V2000).unwrap();
    assert!(v2.text.contains("M  SDS EXP  1   1"), "{}", v2.text);
    assert!(v2.text.contains("M  SXX   1 vendor"));
    assert!(v2.text.contains("M  SCD   2"));
    assert!(v2.text.contains("M  CRS   1"));
    for key in ["V2000:TOOLONG", "UNKNOWN", "CSTATE", "ODD"] {
        let o = Omission::SGroupField {
            sgroup: 0,
            key: key.into(),
        };
        assert!(v2.omitted.contains(&o), "{key}: {:?}", v2.omitted);
    }
    let again = read_annotated_mol(&v2.text, 0).unwrap();
    assert_eq!(again.sgroups().len(), 3);
    let data = &again.sgroups()[1].fields;
    assert!(
        data.contains(&("FIELDDATA".into(), long.clone())),
        "{data:?}"
    );
    assert!(
        again.sgroups()[0]
            .fields
            .contains(&("V2000:SXX".into(), "vendor".into()))
    );

    let v3 = write_annotated_mol(&doc, MolFormat::V3000).unwrap();
    assert!(v3.text.contains("XBCORR=(2 1 2)"), "{}", v3.text);
    assert!(v3.text.contains("CBONDS=(1 1)"));
    assert!(v3.omitted.contains(&Omission::SGroupField {
        sgroup: 0,
        key: "V2000:SXX".into()
    }));
    assert_eq!(read_annotated_mol(&v3.text, 0).unwrap().sgroups().len(), 3);

    // Removing a bond leaves half an XBCORR pair and no CSTATE bond.
    let (cut, _) = doc.remove_bonds(&[BondIdx(0)]).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let out = write_annotated_mol(&cut, format).unwrap();
        for key in ["XBCORR", "CSTATE"] {
            let o = Omission::RemovedReference {
                sgroup: 0,
                key: key.into(),
            };
            assert!(
                out.omitted.contains(&o),
                "{format:?} {key}: {:?}",
                out.omitted
            );
        }
        read_annotated_mol(&out.text, 0).unwrap();
    }
}

#[test]
fn v2000_extras_and_removed_bond_references() {
    let extra = with(
        V2000,
        "M  END",
        "M  SDS EXP  1   1\nM  SST  1   2 ALT\nM  SNC  1   1   2\nM  SBT  1   2   1\n\
         M  SBT  1   1   0\nM  SCL   1 AA\nM  SXY   1 odd\nM  CRS   2  2   6   7\nM  END",
    );
    let doc = read_annotated_mol(&extra, 0).unwrap();
    let fields = &doc.sgroups()[0].fields;
    for key in ["ESTATE", "CLASS", "COMPNO", "V2000:SXY"] {
        assert!(fields.iter().any(|(k, _)| k == key), "{key}: {fields:?}");
    }
    let out = write_annotated_mol(&doc, MolFormat::V2000).unwrap();
    assert!(out.text.contains("M  SBT  1   2 1"), "{}", out.text);
    let (cut, _) = doc.remove_atoms(&[AtomIdx(6)]).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let out = write_annotated_mol(&cut, format).unwrap();
        assert!(!out.omitted.is_empty());
        read_annotated_mol(&out.text, 0).unwrap();
    }
}

#[test]
fn sdf_and_cdxml_edges() {
    // An unrepresentable SD data item is reported, not written.
    let mut doc = read_annotated_mol(V2000, 0).unwrap();
    doc.set_property("bad<name>", "v");
    doc.set_property("blank", "a\n\nb");
    doc.set_property("empty", "");
    let out = write_annotated_sdf(&[doc], MolFormat::V2000).unwrap();
    assert!(
        out.omitted
            .contains(&(0, Omission::Property("bad<name>".into())))
    );
    assert!(
        out.omitted
            .contains(&(0, Omission::Property("blank".into())))
    );
    let back = read_annotated_sdf(&out.text).unwrap();
    assert_eq!(back[0].property("empty"), Some(""));

    let empty = read_annotated_cdxml("<CDXML><page><fragment/></page></CDXML>").unwrap();
    assert!(empty.iter().all(|d| d.conformers().is_empty()));
}

#[test]
fn annotated_cdxml_refuses_what_the_tolerant_parser_would_drop() {
    let doc = r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14 0" NodeType="GenericNickname" GenericNickname="Foo"/><b B="1" E="2"/></fragment></page></CDXML>"#;
    let error = read_annotated_cdxml(doc).unwrap_err();
    assert!(matches!(error, AnnotatedIoError::Cdxml(_)), "{error}");
    assert!(error.to_string().contains("Foo"), "{error}");
}
