//! ChemDraw-saved CDXML files from RDKit's test corpus (BSD-3, see
//! `validation/rdkit_cdxml/README.md`): abbreviation expansion (#1316),
//! generic labels and query bonds (#1317), and writer round trips (#1319).
use std::path::{Path, PathBuf};

use chematic_core::{BondOrder, GenericLabel, Molecule, QueryLabel};
use chematic_mol::{
    CdxmlError, CdxmlParseLimits, CdxmlParseOptions, CdxmlParseReport, parse_cdxml_all,
    parse_cdxml_all_with_report, write_cdxml,
};

fn corpus_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation/rdkit_cdxml")
}

fn read(name: &str) -> String {
    std::fs::read_to_string(corpus_dir().join(name)).unwrap()
}

fn corpus() -> Vec<String> {
    fn walk(dir: &Path, base: &Path, out: &mut Vec<String>) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(&path, base, out);
            } else if path.extension().is_some_and(|ext| ext == "cdxml") {
                let relative = path.strip_prefix(base).unwrap();
                out.push(relative.to_string_lossy().replace('\\', "/"));
            }
        }
    }
    let mut names = Vec::new();
    walk(&corpus_dir(), &corpus_dir(), &mut names);
    names.sort();
    names
}

fn intentionally_invalid(name: &str) -> bool {
    name.starts_with("bad-") || name == "malformed.cdxml"
}

fn report(input: &str) -> Result<CdxmlParseReport, CdxmlError> {
    parse_cdxml_all_with_report(
        input,
        &CdxmlParseOptions::default(),
        &CdxmlParseLimits::default(),
    )
}

fn canonical(mol: &Molecule) -> String {
    chematic_smiles::canonical_smiles(mol)
}

/// Canonical SMILES with aromaticity perceived, so a Kekulé ChemDraw ring
/// and RDKit's aromatic spelling compare equal.
fn normalized(mol: &Molecule) -> String {
    let mut mol = mol.clone();
    chematic_perception::aromatize(&mut mol);
    canonical(&mol)
}

fn normalized_smiles(smiles: &str) -> String {
    // RDKit writes R groups as `[*:n]`; chematic reads them as plain `*`.
    let mut cleaned = String::new();
    let mut rest = smiles;
    while let Some(start) = rest.find("[*:") {
        cleaned.push_str(&rest[..start]);
        cleaned.push_str("[*]");
        let tail = &rest[start..];
        rest = &tail[tail.find(']').unwrap() + 1..];
    }
    cleaned.push_str(rest);
    normalized(&chematic_smiles::parse(&cleaned).unwrap())
}

fn sorted(mut values: Vec<String>) -> Vec<String> {
    values.sort();
    values
}

#[test]
fn every_valid_corpus_file_parses_with_the_report_api() {
    let names = corpus();
    assert!(names.len() >= 60, "corpus missing: {}", names.len());
    for name in names.iter().filter(|name| !intentionally_invalid(name)) {
        let parsed = report(&read(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert!(!parsed.molecules.is_empty(), "{name}");
    }
}

#[test]
fn strict_api_reads_every_valid_file() {
    for name in corpus().iter().filter(|name| !intentionally_invalid(name)) {
        parse_cdxml_all(&read(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    }
}

/// Every query label and bond order, per molecule, in reading order.
fn query_features(mols: &[(Molecule, Vec<(f64, f64)>)]) -> Vec<(Vec<QueryLabel>, Vec<String>)> {
    mols.iter()
        .map(|(mol, _)| {
            let labels = mol
                .atoms()
                .filter_map(|(idx, _)| mol.query_label(idx).cloned())
                .collect();
            let mut orders: Vec<String> = mol
                .bonds()
                // Wedges are stereo display, not a bond kind, and the writer
                // chooses its own.
                .map(|(_, bond)| match bond.order {
                    BondOrder::Up | BondOrder::Down => "Single".to_string(),
                    order => format!("{order:?}"),
                })
                .collect();
            orders.sort();
            (labels, orders)
        })
        .collect()
}

#[test]
fn element_lists_g_and_hydrogen_bonds_survive_a_round_trip() {
    for (name, needle) in [
        ("element-list.cdxml", "ElementList=\"6 7 8 16\""),
        ("queries/qatom_notlist.cdxml", "ElementList=\"NOT 6 7 8\""),
        ("chemdraw_template5.cdxml", "GenericNickname=\"G\""),
        ("queries/qbond_hydrogen.cdxml", "Order=\"hydrogen\""),
    ] {
        let first = parse_cdxml_all(&read(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let written: Vec<String> = first
            .iter()
            .map(|(mol, coords)| write_cdxml(mol, coords))
            .collect();
        assert!(
            written.iter().any(|w| w.contains(needle)),
            "{name}: {needle}"
        );
        let again: Vec<_> = written
            .iter()
            .flat_map(|w| parse_cdxml_all(w).unwrap_or_else(|e| panic!("{name}: {e}")))
            .collect();
        assert_eq!(query_features(&again), query_features(&first), "{name}");
    }
}

#[test]
fn a_hydrogen_bond_adds_no_valence() {
    let mols = parse_cdxml_all(&read("queries/qbond_hydrogen.cdxml")).unwrap();
    assert!(
        mols.iter()
            .any(|(mol, _)| mol.bonds().any(|(_, bond)| bond.order == BondOrder::Zero))
    );
}

#[test]
fn matches_rdkit_expected_structures() {
    let expected: serde_json::Value = serde_json::from_str(&read("expected_smiles.json")).unwrap();
    for (name, smiles) in expected.as_object().unwrap() {
        let got = parse_cdxml_all(&read(name))
            .unwrap_or_else(|error| panic!("{name}: {error}"))
            .iter()
            .map(|(mol, _)| normalized(mol))
            .collect();
        let want = smiles
            .as_array()
            .unwrap()
            .iter()
            .map(|smiles| normalized_smiles(smiles.as_str().unwrap()))
            .collect();
        assert_eq!(sorted(got), sorted(want), "{name}");
    }
}

#[test]
fn parse_write_parse_keeps_canonical_smiles() {
    // chemdraw_template5.cdxml draws plain `Bold` bonds, which read as `Up`
    // without stereo and are written back as wedges that do assign it.
    for name in corpus()
        .iter()
        .filter(|name| !intentionally_invalid(name) && *name != "chemdraw_template5.cdxml")
    {
        let Ok(first) = parse_cdxml_all(&read(name)) else {
            continue;
        };
        for (mol, coords) in &first {
            let written = write_cdxml(mol, coords);
            let again = parse_cdxml_all(&written).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(again.len(), 1, "{name}");
            assert_eq!(canonical(&again[0].0), canonical(mol), "{name}");
        }
    }
}

#[test]
fn hashed_wedges_are_written_directionally() {
    let (mol, coords) = parse_cdxml_all(&read("stereo1.cdxml")).unwrap().remove(0);
    let written = write_cdxml(&mol, &coords);
    assert!(written.contains("Display=\"WedgedHashBegin\""));
    assert!(!written.contains("Display=\"Hash\""));
}

#[test]
fn wavy_alkene_stays_unspecified_after_round_trip() {
    for (mol, coords) in parse_cdxml_all(&read("wavy.cdxml")).unwrap() {
        let again = parse_cdxml_all(&write_cdxml(&mol, &coords)).unwrap();
        assert_eq!(canonical(&again[0].0), canonical(&mol));
    }
}

#[test]
fn abbreviations_expand_and_keep_their_labels() {
    let parsed = report(&read("reaction-with-boc.cdxml")).unwrap();
    let boc = parsed
        .abbreviations
        .iter()
        .find(|abbreviation| abbreviation.label.as_deref() == Some("Boc"))
        .expect("Boc abbreviation is reported");
    let (mol, _) = &parsed.molecules[boc.molecule_index];
    // Boc = C(=O)OC(CH3)3: 7 heavy atoms.
    assert_eq!(boc.atoms.len(), 7);
    let mut elements = boc
        .atoms
        .iter()
        .map(|&atom| mol.atom(atom).element.symbol())
        .collect::<Vec<_>>();
    elements.sort_unstable();
    assert_eq!(elements, ["C", "C", "C", "C", "C", "O", "O"]);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
}

#[test]
fn multi_attachment_abbreviations_follow_bond_ordering() {
    let mols = parse_cdxml_all(&read("stereo5.cdxml")).unwrap();
    assert_eq!(mols.len(), 1);
    let smiles = canonical(&mols[0].0);
    assert!(!smiles.contains('*'), "{smiles}");
    assert!(smiles.contains('@'), "stereo kept: {smiles}");
}

const MISSING_CONNECTION_POINT: &str = r#"<CDXML><page><fragment>
<n id="1" p="0 0"/>
<n id="2" p="10 0" NodeType="Nickname"><fragment>
<n id="3" p="10 0" Element="8"/><n id="4" p="20 0"/>
<b id="5" B="3" E="4"/>
</fragment><t><s>OMe</s></t></n>
<n id="6" p="-10 0"/>
<b id="7" B="1" E="2"/><b id="8" B="6" E="2"/>
</fragment></page></CDXML>"#;

#[test]
fn unexpandable_abbreviation_is_a_typed_error_naming_it() {
    let error = match parse_cdxml_all(MISSING_CONNECTION_POINT) {
        Ok(_) => panic!("ambiguous attachment accepted"),
        Err(error) => error,
    };
    assert_eq!(error.unexpandable_abbreviation(), Some("OMe"));
    assert!(
        error
            .to_string()
            .starts_with("cannot expand CDXML abbreviation \"OMe\"")
    );
    assert!(!matches!(error, CdxmlError::UnknownAtomRef(_)));
}

#[test]
fn single_atom_abbreviation_without_connection_point_attaches_to_that_atom() {
    let input = r#"<CDXML><page><fragment>
<n id="1" p="0 0" Element="8"/>
<n id="2" p="10 0" NodeType="Fragment"><fragment><n id="3" p="10 0"/></fragment></n>
<b id="4" B="1" E="2"/>
</fragment></page></CDXML>"#;
    let (mol, _) = parse_cdxml_all(input).unwrap().remove(0);
    assert_eq!(canonical(&mol), "OC");
}

#[test]
fn generic_query_labels_parse_strictly_as_labelled_wildcards() {
    // #1331: MH used to be refused in strict mode.
    let input = read("queries/qatom_MH.cdxml");
    let (mol, _) = parse_cdxml_all(&input).unwrap().remove(0);
    let labelled: Vec<_> = mol
        .atoms()
        .filter_map(|(idx, _)| mol.generic_label(idx))
        .collect();
    assert_eq!(labelled, vec![GenericLabel::MH]);
    // The report API keeps the label too and no longer diagnoses it.
    let parsed = report(&input).unwrap();
    let (reported, _) = &parsed.molecules[0];
    assert_eq!(
        reported
            .atoms()
            .filter_map(|(idx, _)| reported.generic_label(idx))
            .count(),
        1
    );
    assert!(
        parsed
            .diagnostics
            .iter()
            .all(|d| d.code != "generic_query_atom_as_wildcard"),
        "{:?}",
        parsed.diagnostics
    );
}

fn generic_labels(mols: &[(Molecule, Vec<(f64, f64)>)]) -> Vec<(usize, GenericLabel)> {
    let mut out: Vec<_> = mols
        .iter()
        .flat_map(|(mol, _)| {
            mol.atoms()
                .filter_map(|(idx, _)| mol.generic_label(idx).map(|label| (idx.0 as usize, label)))
                .collect::<Vec<_>>()
        })
        .collect();
    out.sort();
    out
}

#[test]
fn generic_query_labels_survive_a_cdxml_round_trip() {
    let files = [
        "query-atoms.cdxml",
        "query-any-labels.cdxml",
        "explicit-hydrogens.cdxml",
        "floating-protecting-group.cdxml",
        "chemdraw_template1.cdxml",
        "queries/qatom_MH.cdxml",
        "queries/qrestrict_freesites_1.cdxml",
        "queries/qrestrict_implicit_hs.cdxml",
        "queries/qrestrict_ringbond_asdrawn.cdxml",
        "queries/qrestrict_ringbond_simple.cdxml",
        "queries/qrestrict_sub_exact_2.cdxml",
        "queries/qrestrict_sub_upto_2.cdxml",
        "queries/qrestrict_unsat_present.cdxml",
    ];
    let mut total = 0;
    for name in files {
        let first = report(&read(name))
            .unwrap_or_else(|e| panic!("{name}: {e}"))
            .molecules;
        let labels = generic_labels(&first);
        assert!(!labels.is_empty(), "{name}: no generic label kept");
        total += labels.len();
        let written: Vec<_> = first
            .iter()
            .map(|(mol, coords)| write_cdxml(mol, coords))
            .collect();
        assert!(
            written
                .iter()
                .any(|text| text.contains("NodeType=\"GenericNickname\"")),
            "{name}"
        );
        let again: Vec<_> = written
            .iter()
            .flat_map(|text| report(text).unwrap().molecules)
            .collect();
        assert_eq!(generic_labels(&again), labels, "{name}");
        let atoms = |mols: &[(Molecule, Vec<(f64, f64)>)]| {
            mols.iter().map(|(m, _)| m.atom_count()).sum::<usize>()
        };
        assert_eq!(atoms(&again), atoms(&first), "{name}");
    }
    // Every A/Q/MH/a label in the valid files (the corpus has 19; three are
    // in the intentionally invalid `bad-cdxml` / `malformed`).
    assert_eq!(total, 16);
}

#[test]
fn lower_case_a_reads_as_a_and_unknown_labels_still_refuse() {
    let wrap = |label: &str| {
        format!(
            r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14 0" NodeType="GenericNickname" GenericNickname="{label}"/><b B="1" E="2"/></fragment></page></CDXML>"#
        )
    };
    let (mol, _) = parse_cdxml_all(&wrap("a")).unwrap().remove(0);
    assert_eq!(
        mol.generic_label(chematic_core::AtomIdx(1)),
        Some(GenericLabel::A)
    );
    assert!(write_cdxml(&mol, &[]).contains("GenericNickname=\"A\""));
    for label in ["Q", "QH", "X", "XH", "M", "AH"] {
        let (mol, _) = parse_cdxml_all(&wrap(label)).unwrap().remove(0);
        assert_eq!(
            mol.generic_label(chematic_core::AtomIdx(1))
                .map(GenericLabel::symbol),
            Some(label)
        );
    }
    assert!(matches!(
        parse_cdxml_all(&wrap("Foo")),
        Err(CdxmlError::UnsupportedPseudoatomLabel(label)) if label == "Foo"
    ));
    let parsed = report(&wrap("Foo")).unwrap();
    assert_eq!(parsed.diagnostics[0].code, "unrecognized_generic_label");
}

#[test]
fn query_bond_orders_map_to_core_query_bonds() {
    for (name, order) in [
        ("anybond.cdxml", BondOrder::QueryAny),
        ("queries/furan_sa.cdxml", BondOrder::QuerySingleOrAromatic),
        ("queries/furan_da.cdxml", BondOrder::QueryDoubleOrAromatic),
        ("queries/furan_sd.cdxml", BondOrder::QuerySingleOrDouble),
    ] {
        let mols = parse_cdxml_all(&read(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (mol, coords) = &mols[0];
        assert!(
            mol.bonds().any(|(_, bond)| bond.order == order),
            "{name}: {order:?}"
        );
        let again = parse_cdxml_all(&write_cdxml(mol, coords)).unwrap();
        assert!(
            again[0].0.bonds().any(|(_, bond)| bond.order == order),
            "{name}"
        );
    }
}

#[test]
fn unrepresentable_bond_is_dropped_with_a_diagnostic_in_the_report() {
    let input =
        read("queries/qbond_hydrogen.cdxml").replace("Order=\"hydrogen\"", "Order=\"ionic\"");
    assert_eq!(
        parse_cdxml_all(&input)
            .err()
            .and_then(|e| e.unsupported_bond_order().map(str::to_string))
            .as_deref(),
        Some("ionic")
    );
    let parsed = report(&input).unwrap();
    assert_eq!(parsed.molecules.len(), 1);
    assert_eq!(parsed.diagnostics.len(), 1);
    assert_eq!(parsed.diagnostics[0].code, "unsupported_bond_order_dropped");
}

fn nickname_doc(inner: &str, outer_extra: &str, bonds: &str) -> String {
    format!(
        r#"<CDXML><page><fragment>
<n id="1" p="0 0"/>
<n id="2" p="10 0" NodeType="Nickname"{outer_extra}><fragment>{inner}</fragment><t><s>Me&amp;Co</s></t></n>
{bonds}
</fragment></page></CDXML>"#
    )
}

fn expansion_error(input: &str) -> String {
    match parse_cdxml_all(input) {
        Ok(_) => panic!("expansion accepted"),
        Err(error) => {
            assert_eq!(error.unexpandable_abbreviation(), Some("Me&Co"), "{error}");
            error.to_string()
        }
    }
}

#[test]
fn connection_point_must_have_exactly_one_bond_to_a_known_atom() {
    let two_bonds = nickname_doc(
        r#"<n id="3" p="10 0"/><n id="4" p="20 0"/><n id="9" NodeType="ExternalConnectionPoint"/>
<b B="3" E="9"/><b B="4" E="9"/>"#,
        "",
        r#"<b B="1" E="2"/>"#,
    );
    assert!(expansion_error(&two_bonds).contains("exactly one bond"));
    let unknown = nickname_doc(
        r#"<n id="3" p="10 0"/><n id="9" NodeType="ExternalConnectionPoint"/><b B="9" E="42"/>"#,
        "",
        r#"<b B="1" E="2"/>"#,
    );
    assert!(expansion_error(&unknown).contains("unknown atom 42"));
}

#[test]
fn bond_ordering_selects_numbered_connection_points() {
    let inner = r#"<n id="3" p="10 0" Element="8"/><n id="4" p="20 0" Element="7"/>
<n id="8" NodeType="ExternalConnectionPoint" ExternalConnectionNum="2"/>
<n id="9" NodeType="ExternalConnectionPoint" ExternalConnectionNum="1"/>
<b B="3" E="4"/><b B="3" E="8"/><b B="4" E="9"/>"#;
    let bonds = r#"<n id="5" p="30 0" Element="9"/>
<b id="20" B="1" E="2"/><b id="21" B="5" E="2"/>"#;
    let input = nickname_doc(inner, r#" BondOrdering="21 20""#, bonds);
    let (mol, _) = parse_cdxml_all(&input).unwrap().remove(0);
    // Bond 21 (F) takes connection 1 (N); bond 20 (C) takes connection 2 (O).
    assert_eq!(
        canonical(&mol),
        canonical(&chematic_smiles::parse("CONF").unwrap())
    );
    let missing = nickname_doc(inner, r#" BondOrdering="21 0 20""#, bonds);
    assert!(expansion_error(&missing).contains("no external connection point for bond 20"));
}

#[test]
fn report_lists_label_free_and_unexpanded_nodes() {
    let input = r#"<CDXML><page><fragment>
<n id="1" p="0 0"/>
<n id="2" p="10 0" NodeType="Fragment"><fragment><n id="3" p="10 0"/></fragment></n>
<n id="4" p="20 0" NodeType="Nickname"/>
<n id="5" p="30 0" NodeType="ExternalConnectionPoint"/>
<n p="40 0"><fragment/><fragment><n id="6" p="40 0"/></fragment></n>
<b B="1" E="2"/><b B="2" E="4"/><b B="4" E="5"/>
</fragment></page></CDXML>"#;
    let parsed = report(input).unwrap();
    assert_eq!(parsed.abbreviations.len(), 1);
    assert_eq!(parsed.abbreviations[0].label, None);
    assert_eq!(parsed.abbreviations[0].node_id, "2");
    let codes = parsed
        .diagnostics
        .iter()
        .map(|diagnostic| diagnostic.code)
        .collect::<Vec<_>>();
    assert_eq!(
        codes,
        [
            "nested_fragment_ignored",
            "connection_point_dropped",
            "unexpanded_abbreviation"
        ]
    );
    assert_eq!(canonical(&parsed.molecules[0].0), "[*]CC");
}

#[test]
fn unlabelled_abbreviation_error_names_the_node() {
    let input = r#"<CDXML><page><fragment>
<n id="1" p="0 0"/>
<n id="2" p="10 0" NodeType="Nickname"><fragment><n id="3"/><n id="4"/><b B="3" E="4"/></fragment></n>
<b B="1" E="2"/>
</fragment></page></CDXML>"#;
    let error = parse_cdxml_all(input).err().unwrap();
    assert_eq!(error.unexpandable_abbreviation(), Some("node 2"));
    assert_eq!(
        CdxmlError::MissingBondEndpoint.unexpandable_abbreviation(),
        None
    );
    assert_eq!(
        CdxmlError::InvalidDocument("x".into()).unexpandable_abbreviation(),
        None
    );
}

#[test]
fn expansion_respects_the_atom_limit() {
    let input = nickname_doc(
        r#"<n id="3"/><n id="4"/><n id="5"/><n id="9" NodeType="ExternalConnectionPoint"/>
<b B="3" E="4"/><b B="4" E="5"/><b B="3" E="9"/>"#,
        "",
        r#"<b B="1" E="2"/>"#,
    );
    let limits = CdxmlParseLimits {
        max_atoms: 3,
        ..CdxmlParseLimits::default()
    };
    let error = chematic_mol::parse_cdxml_all_with_limits(&input, &limits)
        .err()
        .unwrap();
    assert!(matches!(
        error,
        CdxmlError::ResourceLimit {
            resource: "atoms",
            ..
        }
    ));
}

#[test]
fn unrecognized_generic_label_is_reported_not_guessed() {
    let input = r#"<CDXML><page><fragment>
<n id="1" p="0 0" NodeType="GenericNickname" GenericNickname="Foo"/>
<n id="2" p="10 0"/><b B="1" E="2"/>
</fragment></page></CDXML>"#;
    assert!(parse_cdxml_all(input).is_err());
    let parsed = report(input).unwrap();
    assert_eq!(parsed.diagnostics[0].code, "unrecognized_generic_label");
    assert_eq!(parsed.diagnostics[0].object_id.as_deref(), Some("1"));
}

#[test]
fn generic_query_labels_export_to_v2000_and_v3000_query_symbols() {
    use chematic_mol::{MolMetadata, parse_mol, parse_mol_v3000, write_mol, write_mol_v3000};
    for label in GenericLabel::ALL {
        let input = format!(
            r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14 0" NodeType="GenericNickname" GenericNickname="{}"/><b B="1" E="2"/></fragment></page></CDXML>"#,
            label.symbol()
        );
        let (mol, coords) = parse_cdxml_all(&input).unwrap().remove(0);
        let v2000 = write_mol(&mol, &MolMetadata::default());
        let atom_line = v2000.lines().nth(5).unwrap();
        assert_eq!(atom_line[31..34].trim(), label.symbol(), "{v2000}");
        let (back, _) = parse_mol(&v2000).unwrap();
        assert_eq!(back.generic_label(chematic_core::AtomIdx(1)), Some(label));

        let v3000 = write_mol_v3000(&mol, &MolMetadata::default(), &coords);
        assert!(v3000.contains(&format!(" {} ", label.symbol())), "{v3000}");
        let (back, _) = parse_mol_v3000(&v3000).unwrap();
        assert_eq!(back.generic_label(chematic_core::AtomIdx(1)), Some(label));
    }
}
