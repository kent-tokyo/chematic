//! File round trips for metadata-preserving edits: CTfile (V2000, V3000,
//! SDF) and CDXML read into an `AnnotatedMolecule`, edited, written and read
//! back must keep S-groups, index-bearing S-group fields, coordinates and
//! properties attached to the same atoms.

use chematic_core::annotated::AnnotatedMolecule;
use chematic_core::{AtomIdx, BondIdx};
use chematic_mol::MolFormat;
use chematic_mol::annotated_io::{
    Omission, read_annotated_cdxml, read_annotated_mol, read_annotated_sdf, write_annotated_cdxml,
    write_annotated_mol, write_annotated_sdf,
};

const V2000: &str = include_str!("fixtures/annotated/sgroups_v2000.mol");

/// Everything a file carries, in a comparable form. Source references are
/// left out: a re-read file names its own positions.
fn file_view(doc: &AnnotatedMolecule) -> String {
    use std::fmt::Write;
    let m = doc.molecule();
    let mut s = String::new();
    writeln!(s, "props {:?}", doc.properties()).unwrap();
    for (i, atom) in m.atoms() {
        writeln!(
            s,
            "atom {} {:?} q={} props={:?}",
            i.0,
            atom.element,
            atom.charge,
            doc.atom_properties(i)
        )
        .unwrap();
    }
    for (i, bond) in m.bonds() {
        // `ctfile:endpts` names source atoms; show the current atoms instead.
        let props: Vec<(String, String)> = doc
            .bond_properties(i)
            .iter()
            .map(|(k, v)| match k.as_str() {
                "ctfile:endpts" => (k.clone(), resolve_endpoints(doc, i, v)),
                _ => (k.clone(), v.clone()),
            })
            .collect();
        writeln!(
            s,
            "bond {} {}-{} {:?} props={props:?}",
            i.0, bond.atom1.0, bond.atom2.0, bond.order,
        )
        .unwrap();
    }
    for c in doc.conformers() {
        let rounded: Vec<[i64; 3]> = c
            .points
            .iter()
            .map(|p| p.map(|v| (v * 1e4).round() as i64))
            .collect();
        writeln!(s, "conformer 3d={} {rounded:?}", c.is_3d).unwrap();
    }
    for (i, g) in doc.sgroups().iter().enumerate() {
        writeln!(s, "sgroup {i} {g:?} refs={:?}", doc.sgroup_index_fields(i)).unwrap();
    }
    s
}

fn resolve_endpoints(doc: &AnnotatedMolecule, bond: BondIdx, text: &str) -> String {
    let input = doc.bond_source(bond).unwrap().input;
    let current: Vec<String> = text
        .split_whitespace()
        .map(|t| {
            let index: u32 = t.parse().unwrap();
            (0..doc.molecule().atom_count() as u32)
                .find(|&a| {
                    doc.atom_source(AtomIdx(a))
                        == Some(chematic_core::annotated::SourceRef { input, index })
                })
                .map_or("gone".to_owned(), |a| a.to_string())
        })
        .collect();
    current.join(" ")
}

fn reread(doc: &AnnotatedMolecule, format: MolFormat) -> (AnnotatedMolecule, Vec<Omission>) {
    let written = write_annotated_mol(doc, format).unwrap();
    let back =
        read_annotated_mol(&written.text, 0).unwrap_or_else(|e| panic!("{e}\n{}", written.text));
    (back, written.omitted)
}

fn reversed(n: usize) -> Vec<AtomIdx> {
    (0..n as u32).rev().map(AtomIdx).collect()
}

#[test]
fn v2000_sgroups_are_typed_on_read() {
    let doc = read_annotated_mol(V2000, 7).unwrap();
    assert_eq!(doc.property("_Name"), Some("annotated fixture"));
    assert_eq!(doc.property("_MolFileComments"), Some("fixture comment"));
    assert_eq!(doc.conformers().len(), 1);
    assert!(!doc.conformers()[0].is_3d);
    assert_eq!(doc.atom_source(AtomIdx(4)).unwrap().input, 7);
    let g = doc.sgroups();
    assert_eq!(
        g.iter().map(|g| g.kind.as_str()).collect::<Vec<_>>(),
        ["SUP", "SRU", "DAT", "MUL"]
    );
    assert_eq!(g[0].atoms, [AtomIdx(3), AtomIdx(4), AtomIdx(5)]);
    assert_eq!(g[0].bonds, [BondIdx(2)]);
    assert_eq!(
        g[0].fields,
        [
            ("EXTINDEX".to_owned(), "1".to_owned()),
            ("LABEL".to_owned(), "OEt".to_owned())
        ]
    );
    let sup = doc.sgroup_index_fields(0);
    assert_eq!(sup[0].key, "SAP");
    assert_eq!(sup[0].atoms, [Some(AtomIdx(3)), Some(AtomIdx(1))]);
    assert_eq!(sup[0].text, "1");
    assert_eq!(sup[1].key, "CSTATE");
    assert_eq!(sup[1].bonds, [Some(BondIdx(2))]);
    let field = |i: usize, key: &str| {
        g[i].fields
            .iter()
            .filter(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
            .collect::<Vec<_>>()
    };
    assert_eq!(field(1, "CONNECT"), ["HT"]);
    assert_eq!(field(1, "LABEL"), ["n"]);
    assert_eq!(field(1, "BRKXYZ").len(), 2);
    assert_eq!(field(2, "FIELDNAME"), ["pKa"]);
    assert_eq!(field(2, "FIELDDATA"), ["4.5"]);
    assert_eq!(g[2].parent, Some(0));
    assert_eq!(field(3, "MULT"), ["2"]);
    assert_eq!(doc.sgroup_index_fields(3)[0].key, "PATOMS");
}

#[test]
fn v2000_and_v3000_round_trips_are_lossless() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let (back, omitted) = reread(&doc, format);
        let expected_omitted = match format {
            // The `M  SDT` field type column has no V3000 keyword.
            MolFormat::V3000 => vec![Omission::SGroupField {
                sgroup: 2,
                key: "FIELDTYPE".into(),
            }],
            MolFormat::V2000 => Vec::new(),
        };
        assert_eq!(omitted, expected_omitted, "{format}");
        let mut expected = doc.clone();
        if format == MolFormat::V3000 {
            expected = without_v2000_keys(&expected);
        }
        assert_eq!(file_view(&back), file_view(&expected), "{format}");
    }
}

/// `doc` without the V2000-only S-group keys (`V2000:*`, `FIELDTYPE`),
/// which a V3000 file cannot hold (rebuilt through the public API).
fn without_v2000_keys(doc: &AnnotatedMolecule) -> AnnotatedMolecule {
    let mut out = AnnotatedMolecule::new(doc.molecule().clone(), 0);
    for (k, v) in doc.properties() {
        out.set_property(k.clone(), v.clone());
    }
    for c in doc.conformers() {
        out.add_conformer(c.clone()).unwrap();
    }
    for (i, group) in doc.sgroups().iter().enumerate() {
        let mut group = group.clone();
        group
            .fields
            .retain(|(k, _)| !k.starts_with("V2000:") && k != "FIELDTYPE");
        out.add_sgroup(group).unwrap();
        for f in doc.sgroup_index_fields(i) {
            out.add_sgroup_index_field(i, f.clone()).unwrap();
        }
    }
    out
}

#[test]
fn renumbering_rewrites_indices_inside_sgroup_fields_in_the_file() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    let n = doc.molecule().atom_count();
    let (moved, outcome) = doc.renumber_atoms(&reversed(n)).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let text = write_annotated_mol(&moved, format).unwrap().text;
        // Atom 4 (attachment) is now atom 5; leaving atom 2 is now atom 7.
        let sap_atom = outcome.map.atom(AtomIdx(3)).unwrap().0 + 1;
        let leaving = outcome.map.atom(AtomIdx(1)).unwrap().0 + 1;
        let expected = match format {
            MolFormat::V2000 => format!("M  SAP   1  1 {sap_atom:>3} {leaving:>3} 1"),
            MolFormat::V3000 => format!("SAP=(3 {sap_atom} {leaving} 1)"),
        };
        assert!(text.contains(&expected), "{format}: {expected}\n{text}");
        let back = read_annotated_mol(&text, 0).unwrap();
        let (restored, _) = back.renumber_atoms(&reversed(n)).unwrap();
        let mut original = doc.clone();
        if format == MolFormat::V3000 {
            original = without_v2000_keys(&original);
        }
        assert_eq!(file_view(&restored), file_view(&original), "{format}");
    }
}

#[test]
fn removed_references_are_reported_not_written_stale() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    // Removing the leaving atom (C2) keeps the attachment point with no
    // leaving atom, and drops the CSTATE bond 2-4 (bond 3).
    let (without_leaving, _) = doc.remove_atoms(&[AtomIdx(1)]).unwrap();
    let written = write_annotated_mol(&without_leaving, MolFormat::V2000).unwrap();
    assert!(
        written.text.contains("M  SAP   1  1   3   0 1"),
        "{}",
        written.text
    );
    assert!(written.omitted.contains(&Omission::RemovedReference {
        sgroup: 0,
        key: "CSTATE".into()
    }));
    // Removing the attachment atom itself drops the SAP entry, reported.
    let (without_attachment, _) = doc.remove_atoms(&[AtomIdx(3)]).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let written = write_annotated_mol(&without_attachment, format).unwrap();
        assert!(!written.text.contains("SAP"), "{}", written.text);
        assert!(written.omitted.contains(&Omission::RemovedReference {
            sgroup: 0,
            key: "SAP".into()
        }));
        read_annotated_mol(&written.text, 0).unwrap();
    }
}

#[test]
fn seeded_edit_sequences_survive_a_file_round_trip() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |bound: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % bound as u64) as usize
    };
    for _ in 0..200 {
        let mut cur = doc.clone();
        for _ in 0..1 + next(3) {
            let n = cur.molecule().atom_count();
            if n <= 2 {
                break;
            }
            if next(2) == 0 {
                let mut order: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).collect();
                for i in (1..n).rev() {
                    order.swap(i, next(i + 1));
                }
                cur = cur.renumber_atoms(&order).unwrap().0;
            } else {
                cur = cur.remove_atoms(&[AtomIdx(next(n) as u32)]).unwrap().0;
            }
        }
        // Removed references have no file form; drop them before comparing.
        let expected = without_dangling(&cur);
        let (back, _) = reread(&cur, MolFormat::V2000);
        assert_eq!(file_view(&back), file_view(&expected));
        let (back3, _) = reread(&cur, MolFormat::V3000);
        assert_eq!(file_view(&back3), file_view(&without_v2000_keys(&expected)));
    }
}

/// `doc` with index fields whose anchor was removed dropped, `None` slots of
/// list fields removed, and V2000-only keys kept (what a V2000 file holds).
fn without_dangling(doc: &AnnotatedMolecule) -> AnnotatedMolecule {
    let mut out = AnnotatedMolecule::new(doc.molecule().clone(), 0);
    for (k, v) in doc.properties() {
        out.set_property(k.clone(), v.clone());
    }
    for c in doc.conformers() {
        out.add_conformer(c.clone()).unwrap();
    }
    for (i, group) in doc.sgroups().iter().enumerate() {
        out.add_sgroup(group.clone()).unwrap();
        for f in doc.sgroup_index_fields(i) {
            let mut f = f.clone();
            match f.key.as_str() {
                "SAP" | "CSTATE" if f.atoms.first().is_some_and(Option::is_none) => continue,
                "CSTATE" if f.bonds.first().is_some_and(Option::is_none) => continue,
                "SAP" => {}
                _ => {
                    f.atoms.retain(Option::is_some);
                    f.bonds.retain(Option::is_some);
                    if f.atoms.is_empty() && f.bonds.is_empty() {
                        continue;
                    }
                }
            }
            out.add_sgroup_index_field(i, f).unwrap();
        }
    }
    out
}

const V3000: &str = include_str!("fixtures/annotated/sgroups_v3000.mol");

#[test]
fn v3000_maps_source_ids_and_keeps_haptic_endpoints() {
    let doc = read_annotated_mol(V3000, 0).unwrap();
    let g = doc.sgroups();
    assert_eq!(g[0].atoms, [AtomIdx(1), AtomIdx(2)]);
    assert_eq!(g[1].fields[0], ("EXTINDEX".to_owned(), "7".to_owned()));
    assert_eq!(g[2].parent, Some(0));
    assert!(
        g[2].fields
            .contains(&("FIELDDATA".to_owned(), "two words".to_owned()))
    );
    assert_eq!(
        doc.sgroup_index_fields(0)[0].atoms,
        [Some(AtomIdx(1)), Some(AtomIdx(0))]
    );
    assert_eq!(doc.bond_property(BondIdx(4), "ctfile:endpts"), Some("0 1"));
    assert_eq!(
        doc.bond_property(BondIdx(4), "ctfile:v3000"),
        Some("ATTACH=ALL")
    );

    let (back, omitted) = reread(&doc, MolFormat::V3000);
    assert_eq!(omitted, []);
    assert_eq!(file_view(&back), file_view(&doc));

    // Renumbering moves ENDPTS with the atoms, through source references.
    let n = doc.molecule().atom_count();
    let (moved, _) = doc.renumber_atoms(&reversed(n)).unwrap();
    let text = write_annotated_mol(&moved, MolFormat::V3000).unwrap().text;
    assert!(text.contains("ENDPTS=(2 6 5)"), "{text}");
    let back = read_annotated_mol(&text, 0).unwrap();
    let (restored, _) = back.renumber_atoms(&reversed(n)).unwrap();
    assert_eq!(file_view(&restored), file_view(&doc));

    // An endpoint removed by an edit is reported, not written stale.
    let (cut, _) = doc.remove_atoms(&[AtomIdx(1)]).unwrap();
    let written = write_annotated_mol(&cut, MolFormat::V3000).unwrap();
    assert!(!written.text.contains("ENDPTS"));
    assert!(
        written
            .omitted
            .contains(&Omission::BondProperty("ctfile:endpts".into()))
    );
}

#[test]
fn v3000_to_v2000_reports_what_v2000_cannot_hold() {
    let doc = read_annotated_mol(V3000, 0).unwrap();
    let (back, omitted) = reread(&doc, MolFormat::V2000);
    // Bond attributes have no V2000 form; every S-group key does.
    assert_eq!(
        omitted,
        [
            Omission::BondProperty("ctfile:endpts".into()),
            Omission::BondProperty("ctfile:v3000".into()),
        ]
    );
    assert_eq!(back.sgroups(), doc.sgroups());
    for i in 0..doc.sgroups().len() {
        assert_eq!(back.sgroup_index_fields(i), doc.sgroup_index_fields(i));
    }
}

#[test]
fn long_v3000_sgroup_lines_are_continued() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    let mut wide = AnnotatedMolecule::new(doc.molecule().clone(), 0);
    // Readers always record the external index; start with it so the
    // re-read group compares equal.
    let fields = std::iter::once(("EXTINDEX".to_owned(), "1".to_owned()))
        .chain((0..8).map(|i| (format!("KEY{i}"), format!("value-{i}"))))
        .collect();
    let g = chematic_core::annotated::SGroup {
        kind: "DAT".into(),
        atoms: (0..8).map(AtomIdx).collect(),
        bonds: (0..7).map(BondIdx).collect(),
        parent: None,
        fields,
    };
    wide.add_sgroup(g).unwrap();
    let text = write_annotated_mol(&wide, MolFormat::V3000).unwrap().text;
    assert!(
        text.lines().filter(|l| l.ends_with(" -")).count() >= 2,
        "{text}"
    );
    assert!(text.lines().all(|l| l.len() <= 80), "{text}");
    let back = read_annotated_mol(&text, 0).unwrap();
    assert_eq!(back.sgroups(), wide.sgroups());
}

#[test]
fn sdf_records_keep_data_items_in_order() {
    let record = V2000.to_owned() + "> <ID>\nX-1\n\n> <note>\nline one\nline two\n\n$$$$\n";
    let second = V2000.replacen("annotated fixture", "second", 1) + "> <ID>\nX-2\n\n$$$$\n";
    let docs = read_annotated_sdf(&(record + &second)).unwrap();
    assert_eq!(docs.len(), 2);
    assert_eq!(
        docs[0].properties()[2..],
        [
            ("ID".to_owned(), "X-1".to_owned()),
            ("note".to_owned(), "line one\nline two".to_owned()),
        ]
    );
    assert_eq!(docs[1].atom_source(AtomIdx(0)).unwrap().input, 1);
    let (cut, _) = docs[0].remove_atoms(&[AtomIdx(7)]).unwrap();
    let written = write_annotated_sdf(&[cut.clone(), docs[1].clone()], MolFormat::V2000).unwrap();
    assert_eq!(written.omitted, []);
    let back = read_annotated_sdf(&written.text).unwrap();
    assert_eq!(file_view(&back[0]), file_view(&cut));
    assert_eq!(file_view(&back[1]), file_view(&docs[1]));
}

#[test]
fn mol_and_sdf_report_property_losses_per_record() {
    let mut first = read_annotated_mol(V2000, 0).unwrap();
    first.set_property("ID", "X-1");
    first.set_property("empty", "");
    first.set_property("multiline", "line one\nline two");
    first.set_property("bad>name", "");
    first.set_property("", "empty name");
    first.set_property("bad\rname", "value");
    first.set_property("cr", "value\r");
    first.set_property("separator", "$$$$\r");
    first.set_property("separator_spaces", "one\n$$$$  \ntwo");
    first.set_property("blank_line", "one\n\ntwo");
    let mut second = read_annotated_mol(V2000, 1).unwrap();
    second.set_property("ID", "X-2");

    for format in [MolFormat::V2000, MolFormat::V3000] {
        let mol = write_annotated_mol(&first, format).unwrap();
        for (key, _) in first.properties() {
            if key != "_Name" && key != "_MolFileComments" {
                assert!(mol.omitted.contains(&Omission::Property(key.clone())));
            }
        }
        let written = write_annotated_sdf(&[first.clone(), second.clone()], format).unwrap();
        for key in [
            "bad>name",
            "",
            "bad\rname",
            "cr",
            "separator",
            "separator_spaces",
            "blank_line",
        ] {
            assert!(
                written
                    .omitted
                    .contains(&(0, Omission::Property(key.into())))
            );
        }
        for key in ["ID", "empty", "multiline"] {
            assert!(
                !written
                    .omitted
                    .contains(&(0, Omission::Property(key.into())))
            );
        }
        assert!(
            !written
                .omitted
                .contains(&(1, Omission::Property("ID".into())))
        );
        let back = read_annotated_sdf(&written.text).unwrap();
        assert_eq!(back.len(), 2);
        for key in ["ID", "empty", "multiline"] {
            assert_eq!(back[0].property(key), first.property(key));
        }
        assert_eq!(back[1].property("ID"), Some("X-2"));
        for key in [
            "bad>name",
            "",
            "bad\rname",
            "cr",
            "separator",
            "separator_spaces",
            "blank_line",
        ] {
            assert_eq!(back[0].property(key), None);
        }
    }
}

#[test]
fn changed_header_properties_are_reported_and_do_not_break_records() {
    let mut doc = read_annotated_mol(V2000, 0).unwrap();
    doc.set_property("_Name", "name\nwith newline");
    doc.set_property("_MolFileComments", "comment\r\nsecond line");
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let written = write_annotated_mol(&doc, format).unwrap();
        for key in ["_Name", "_MolFileComments"] {
            assert!(written.omitted.contains(&Omission::Property(key.into())));
        }
        let back = read_annotated_mol(&written.text, 0).unwrap();
        assert_eq!(back.property("_Name"), Some("name with newline"));
        assert_eq!(
            back.property("_MolFileComments"),
            Some("comment  second line")
        );
        let sdf = write_annotated_sdf(&[doc.clone()], format).unwrap();
        assert!(
            sdf.omitted
                .contains(&(0, Omission::Property("_Name".into())))
        );
        assert!(
            sdf.omitted
                .contains(&(0, Omission::Property("_MolFileComments".into())))
        );
        assert_eq!(read_annotated_sdf(&sdf.text).unwrap().len(), 1);
    }
}

const CDXML: &str = r#"<CDXML><page><fragment>
<n id="1" p="0 0"/>
<n id="2" p="10 0"/>
<n id="3" p="20 0" NodeType="Nickname"><fragment><n id="4" p="20 0" Element="8"/><n id="5" p="30 0"/><n id="9" NodeType="ExternalConnectionPoint"/><b B="4" E="5"/><b B="9" E="4"/></fragment><t><s>OMe</s></t></n>
<b B="1" E="2"/><b B="2" E="3"/>
</fragment></page></CDXML>"#;

#[test]
fn cdxml_abbreviations_become_sup_sgroups_that_follow_edits() {
    let docs = read_annotated_cdxml(CDXML).unwrap();
    assert_eq!(docs.len(), 1);
    let doc = &docs[0];
    assert_eq!(doc.molecule().atom_count(), 4);
    let sup = &doc.sgroups()[0];
    assert_eq!(sup.kind, "SUP");
    assert!(sup.fields.contains(&("LABEL".to_owned(), "OMe".to_owned())));
    assert_eq!(sup.atoms.len(), 2);
    assert_eq!(doc.conformers()[0].points[1], [10.0, 0.0, 0.0]);

    // Reorder, save as MOL, read back: the abbreviation names the same
    // oxygen and methyl atoms.
    let (moved, _) = doc.renumber_atoms(&reversed(4)).unwrap();
    let (back, _) = reread(&moved, MolFormat::V2000);
    let elements = |d: &AnnotatedMolecule| -> Vec<_> {
        d.sgroups()[0]
            .atoms
            .iter()
            .map(|&a| d.molecule().atom(a).element)
            .collect()
    };
    assert_eq!(elements(&back), elements(doc));

    // CDXML output cannot hold the S-group: it is reported.
    let written = write_annotated_cdxml(doc);
    assert!(written.omitted.contains(&Omission::SGroup(0)));
    let again = read_annotated_cdxml(&written.text).unwrap();
    assert_eq!(again[0].molecule().atom_count(), 4);
    assert_eq!(again[0].conformers(), doc.conformers());
}

#[test]
fn malformed_sgroups_are_refused() {
    let bad_parent = V2000.replace("M  SPL  1   3   1", "M  SPL  1   1   3");
    assert!(read_annotated_mol(&bad_parent, 0).is_err());
    let bad_atom = V2000.replace("M  SAL   3  1   1", "M  SAL   3  1  99");
    assert!(read_annotated_mol(&bad_atom, 0).is_err());
    let undeclared = V2000.replace("M  SMT   4 2", "M  SMT   9 2");
    assert!(read_annotated_mol(&undeclared, 0).is_err());
    let bad_v3000 = V3000.replace("ATOMS=(2 20 30)", "ATOMS=(2 20 31)");
    assert!(read_annotated_mol(&bad_v3000, 0).is_err());
}

// Regressions found by scripts/validation/annotated_io_real_files.py on
// third-party RDKit and Indigo test files.

#[test]
fn data_sgroup_without_atoms_survives_v3000_round_trip() {
    // A DAT S-group attached to the whole molecule has no SAL line.
    let text = "\n  test\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    0.0000 O   0  0\n  1  2  1  0\nM  STY  1   1 DAT\nM  SDT   1 note\nM  SED   1 whole molecule\nM  END\n";
    let doc = read_annotated_mol(text, 0).unwrap();
    assert!(doc.sgroups()[0].atoms.is_empty());
    let (back, omitted) = reread(&doc, MolFormat::V3000);
    assert!(omitted.is_empty(), "{omitted:?}");
    assert_eq!(back.sgroups().len(), 1);
    assert!(back.sgroups()[0].atoms.is_empty());
    // V3000 adds the external index; the other fields are unchanged.
    let fields: Vec<_> = back.sgroups()[0]
        .fields
        .iter()
        .filter(|(k, _)| k != "EXTINDEX")
        .cloned()
        .collect();
    assert_eq!(fields, doc.sgroups()[0].fields);
}

#[test]
fn removed_parent_atoms_are_reported() {
    let doc = read_annotated_mol(V2000, 0).unwrap();
    // The MUL S-group names atom 1 as its parent atom.
    let (edited, _) = doc.remove_atoms(&[AtomIdx(0)]).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let written = write_annotated_mol(&edited, format).unwrap();
        assert!(
            written.omitted.iter().any(|o| matches!(
                o,
                Omission::RemovedReference { key, .. } if key == "PATOMS"
            )),
            "{format:?}: {:?}",
            written.omitted
        );
        read_annotated_mol(&written.text, 0).unwrap();
    }
}

#[test]
fn bracket_coordinates_wider_than_v2000_columns_are_reported() {
    let text = "\n  test\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 1 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1.5 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 BEGIN SGROUP\nM  V30 1 GEN 1 ATOMS=(1 1) BRKXYZ=(9 99999.99 -9999.99 0 99999.99 0 0 0 0 0) -\nM  V30 BRKXYZ=(9 0.5 -0.5 0 0.5 0.5 0 0 0 0)\nM  V30 END SGROUP\nM  V30 END CTAB\nM  END\n";
    let doc = read_annotated_mol(text, 0).unwrap();
    let written = write_annotated_mol(&doc, MolFormat::V2000).unwrap();
    // "-9999.9900" fills all ten columns and would glue onto its neighbour.
    assert!(!written.text.contains("9999.99"), "{}", written.text);
    assert!(
        written.text.contains("M  SDI   1  4    0.5000"),
        "{}",
        written.text
    );
    assert!(written.omitted.contains(&Omission::SGroupField {
        sgroup: 0,
        key: "BRKXYZ".into()
    }));
    read_annotated_mol(&written.text, 0).unwrap();
}

#[test]
fn molecules_over_999_atoms_are_written_as_v3000() {
    let smiles = "C".repeat(1000);
    let mol = chematic_smiles::parse(&smiles).unwrap();
    let doc = AnnotatedMolecule::new(mol, 0);
    let written = write_annotated_mol(&doc, MolFormat::V2000).unwrap();
    assert!(written.text.contains("V3000"));
    let back = read_annotated_mol(&written.text, 0).unwrap();
    assert_eq!(back.molecule().atom_count(), 1000);
}

#[test]
fn either_double_bonds_stay_either_after_a_round_trip() {
    // RDKit test_data/simple_either.mol: a crossed (stereo 3) double bond
    // drawn trans. Writing the drawn coordinates without the marker would
    // let a reader assign E.
    let text = "\n  Mrv0541 \n\n  4  3  0  0  0  0            999 V2000\n   -1.4143    0.6250    0.0000 C   0  0\n   -0.7000    0.2125    0.0000 C   0  0\n    0.0145    0.6250    0.0000 C   0  0\n   -2.1288    0.2125    0.0000 C   0  0\n  1  2  2  3  0  0  0\n  2  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n";
    let doc = read_annotated_mol(text, 0).unwrap();
    let smiles = chematic_smiles::canonical_smiles(doc.molecule());
    assert!(!smiles.contains('/') && !smiles.contains('\\'), "{smiles}");
    let (moved, _) = doc.renumber_atoms(&reversed(4)).unwrap();
    for format in [MolFormat::V2000, MolFormat::V3000] {
        let (back, _) = reread(&moved, format);
        assert_eq!(
            chematic_smiles::canonical_smiles(back.molecule()),
            smiles,
            "{format:?}"
        );
    }
}

#[test]
fn malformed_v3000_sgroup_records_are_refused() {
    let template = "\n  test\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 NSG 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1.5 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 BEGIN SGROUP\nRECORDS\nM  V30 END SGROUP\nM  V30 END CTAB\nM  END\n";
    let doc = |records: &[&str]| {
        let body: Vec<String> = records.iter().map(|r| format!("M  V30 {r}")).collect();
        template
            .replace("NSG", &records.len().to_string())
            .replace("RECORDS", &body.join("\n"))
    };
    let good = doc(&["1 SUP 1 ATOMS=(1 1) SAP=(3 1 0 1) CSTATE=(4 1 0 0 0) LABEL=Me"]);
    read_annotated_mol(&good, 0).unwrap();
    for records in [
        &["1 GEN"][..],
        &["X GEN 1 ATOMS=(1 1)"],
        &["1 GEN 1 ATOMS=(1 1)", "1 GEN 2 ATOMS=(1 2)"],
        &["1 GEN 1 ATOMS=(1 z)"],
        &["1 GEN 1 ATOMS=(2 1)"],
        &["1 GEN 1 ATOMS=(1 9)"],
        &["1 SUP 1 ATOMS=(1 1) SAP=(3 x 0 1)"],
        &["1 SUP 1 ATOMS=(1 1) SAP=(3 1 y 1)"],
        &["1 SUP 1 ATOMS=(1 1) CSTATE=(4 q 0 0 0)"],
    ] {
        assert!(read_annotated_mol(&doc(records), 0).is_err(), "{records:?}");
    }
}

/// SGROUP blocks the V3000 reader accepts but the annotation layer refuses.
#[test]
fn malformed_v3000_sgroups_are_refused() {
    let base = include_str!("fixtures/annotated/sgroups_v3000.mol");
    let good = "M  V30 1 SUP 1 ATOMS=(2 20 30) XBONDS=(1 1) LABEL=CHO SAP=(3 20 10 1) -\n";
    assert!(base.contains(good));
    for (id, atoms, expect) in [
        ("2", "(2 20 30)", "duplicate SGROUP id 2"),
        ("1", "2", "expected a (count ...) list"),
    ] {
        let bad = good
            .replacen("V30 1 ", &format!("V30 {id} "), 1)
            .replace("(2 20 30)", atoms);
        let e = read_annotated_mol(&base.replace(good, &bad), 0).unwrap_err();
        assert!(e.to_string().contains(expect), "{bad}: {e}");
    }
}
