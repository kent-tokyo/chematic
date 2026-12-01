use crate::{
    parse_adf_input, parse_dalton_input, parse_mdff_labeled, parse_mdff_labeled_with_ions,
    write_adf_input, write_dalton_input,
};

#[test]
fn adf_rejects_truncated_or_malformed_cartesian_sections() {
    let valid = "TITLE water\nCHARGE 0 0\nNumber of atoms\n1\nATOMS Cartesian\nO 0 0 0\nEnd\nBasis\nEnd\nGeometry\nEnd\n";
    let malformed = [
        valid.replace("TITLE", "NAME"),
        valid.replace("CHARGE 0 0", "CHARGE x 0"),
        valid.replace("CHARGE 0 0", "CHARGE 0 4294967295"),
        valid.replace("Number of atoms", "NATOMS"),
        valid.replace("\n1\nATOMS", "\nzero\nATOMS"),
        valid.replace("\n1\nATOMS", "\n0\nATOMS"),
        valid.replace("ATOMS Cartesian", "ATOMS Internal"),
        valid.replace("O 0 0 0", "Qq 0 0 0"),
        valid.replace("O 0 0 0", "O no 0 0"),
        valid.replace("O 0 0 0\nEnd", "O 0 0 0\nBad"),
        valid.replace("Geometry\nEnd\n", "Geometry\n"),
    ];
    for input in malformed {
        assert!(parse_adf_input(&input).is_err(), "{input}");
    }
    let mut doc = parse_adf_input(valid).unwrap();
    doc.title.push('\n');
    assert!(write_adf_input(&doc).is_err());
}

#[test]
fn dalton_rejects_bad_basis_atom_headers_and_rows() {
    let valid = "BASIS\nSTO-3G\ntitle\ncomment\nAtomTypes=1 Charge=0 NoSymmetry Angstrom\nCharge=8.0 Atoms=1\nO 0 0 0\n";
    let malformed = [
        valid.replace("BASIS", "OTHER"),
        valid.replace("NoSymmetry", ""),
        valid.replace("AtomTypes=1", "AtomTypes=0"),
        valid.replace("Charge=0", "Charge=bad"),
        valid.replace("Charge=8.0", "Charge=bad"),
        valid.replace("Charge=8.0", "Charge=8.5"),
        valid.replace("Atoms=1", "Atoms=0"),
        valid.replace("Charge=8.0 Atoms=1", "Charge=8.0"),
        valid.replace("O 0 0 0", "O 0 0"),
        valid.replace("O 0 0 0", "O no 0 0"),
    ];
    for input in malformed {
        assert!(parse_dalton_input(&input).is_err(), "{input}");
    }
    let mut doc = parse_dalton_input(valid).unwrap();
    doc.basis = Some("".into());
    assert!(write_dalton_input(&doc).is_err());
}

#[test]
fn labeled_mdff_rejects_truncation_labels_and_invalid_columns() {
    let valid = "1\nlabel\n1 0 0\n0 1 0\n0 0 1\n1\nA\n1\nCartesian\nA 0 0 0 1 2 3 4 5 6\n";
    let malformed = [
        "".into(),
        valid.replace("1\nlabel", "bad\nlabel"),
        valid.replace("\n1\nA\n", "\nno\nA\n"),
        valid.replace("\n1\nA\n", "\n2\nA\n"),
        valid.replace("\nA\n1\n", "\n@\n1\n"),
        valid.replace("\nA\n1\n", "\nA\nno\n"),
        valid.replace("\nA\n1\n", "\nA\n0\n"),
        valid.replace(" 1 2 3 4 5 6", " 1 2 3 4 5 no"),
        valid.replace(" 1 2 3 4 5 6", " 1 2 3 4 5 inf"),
        format!("{valid}extra\n"),
    ];
    for input in malformed {
        assert!(parse_mdff_labeled(&input).is_err(), "{input}");
    }
    assert!(parse_mdff_labeled_with_ions(valid, Some("! B\nmass = 1\n")).is_err());
}

#[test]
fn cacao_rejects_bad_headers_cells_and_atom_rows() {
    use crate::{parse_cacao, write_cacao};
    let source = "water\n1 DIST 0 0 0\nCELL 1, 1, 1, 90, 90, 90\nO 0, 0, 0\n";
    for invalid in [
        "water\n".to_string(),
        source.replace("1 DIST", "0 DIST"),
        source.replace("CELL 1,", "LATTICE 1,"),
        source.replace("CELL 1, 1, 1, 90, 90, 90", "CELL"),
        source.replace("CELL 1, 1, 1, 90, 90, 90", "CELL 1, 1"),
        source.replace("O 0, 0, 0", "O"),
        source.replace("O 0, 0, 0", "O 0, 0"),
        source.replace("O 0, 0, 0", "X# 0, 0, 0"),
        source.replace("O 0, 0, 0", "O bad, 0, 0"),
        source.replace("O 0, 0, 0\n", ""),
    ] {
        assert!(parse_cacao(&invalid).is_err(), "{invalid}");
    }
    let mut doc = parse_cacao(source).unwrap();
    doc.title.push('\n');
    assert!(write_cacao(&doc).is_err());
}

#[test]
fn pcmodel_rejects_malformed_header_coordinate_and_charge() {
    use crate::{parse_pcmodel, write_pcmodel};
    let source = "{PCM water\nNA 1\nATOMTYPES 1\nAT 1,8:0,0,0 C 0\n}\n";
    let doc = parse_pcmodel(source).unwrap();
    assert_eq!(doc.atoms.len(), 1);
    for invalid in [
        source.replace("{PCM", "{ABC"),
        source.replace("NA 1", "NB 1"),
        source.replace("NA 1", "NA 0"),
        source.replace("AT 1,8:0,0,0 C 0", "XX 1,8:0,0,0 C 0"),
        source.replace("1,8:0,0,0", "1,8"),
        source.replace("1,8:0,0,0", "1,8:0,0"),
        source.replace(" C 0", " B C 0"),
        source.replace(" C 0", " Q 0"),
        source.replace(" C 0", " C no"),
    ] {
        assert!(parse_pcmodel(&invalid).is_err(), "{invalid}");
    }
    let mut invalid = doc;
    invalid.title.push('\n');
    assert!(write_pcmodel(&invalid).is_err());
}

#[test]
fn pos_rejects_incomplete_and_repeated_cell_or_basis() {
    use crate::parse_pos;
    let basis =
        "Basis Vectors:\nAtom Lattice Coordinates Cartesian Coordinates\n\nO 0 0 0 0 0 0\n\n";
    let cell = "Primitive vectors\na(1) = 1 0 0\na(2) = 0 1 0\na(3) = 0 0 1\n";
    let valid = format!("1\ntitle\n{cell}{basis}");
    assert!(parse_pos(&valid).is_ok());
    for invalid in [
        "".to_string(),
        "bad\n".into(),
        "1\n".into(),
        "1\ntitle\nPrimitive vectors\n".into(),
        format!("1\ntitle\n{cell}{cell}{basis}"),
        format!("1\ntitle\n{basis}{basis}"),
        "1\ntitle\nBasis Vectors:\n".into(),
        "1\ntitle\nBasis Vectors:\nAtom Lattice Coordinates Cartesian Coordinates\n\n".into(),
    ] {
        assert!(parse_pos(&invalid).is_err(), "{invalid}");
    }
}

#[test]
fn crk_rejects_missing_values_and_unrecognized_structure() {
    use crate::parse_crk;
    let source = include_str!("../tests/data/crk-openbabel-ethanol-3d.xml");
    for invalid in [
        source.replace("ModelStructure", "UnknownStructure"),
        source.replace("<Structure3D>", "<Structure3D/><Structure3D>"),
        source.replace("<Group Charge=\"0\" Spin=\"0\">", "<Group Charge=\"0\">"),
        source.replace("<X>-1.1712</X>", "<X/>"),
        source.replace("<X>-1.1712</X>", "<X><Nested/></X>"),
        source.replace("<Element>O</Element>", ""),
        source.replace(
            "<Group Charge=\"0\" Spin=\"0\">",
            "<Group Charge=\"0\" Spin=\"0\"><Extra/>",
        ),
    ] {
        assert!(parse_crk(&invalid).is_err(), "{invalid}");
    }
}

#[test]
fn jaguar_rejects_incomplete_or_malformed_sections() {
    use crate::parse_jaguar_input;
    let source = "&gen\nmolchg=0 multip=1\n&\n&zmat\nO1 0 0 0\n&\n";
    assert!(parse_jaguar_input(source).is_ok());
    for invalid in [
        source.replace("molchg=0 multip=1", "molchg"),
        source.replace("molchg=0", "molchg=bad"),
        source.replace("O1 0 0 0", "O1 0 0"),
        source.replace("O1 0 0 0", "O1 no 0 0"),
        source.replace("O1 0 0 0", "O1 0 0 0\nO1 1 0 0"),
        source.replace("&gen", "&gen extra"),
        source.replace("&zmat", "&unknown"),
        source.trim_end_matches("&\n").to_string(),
    ] {
        assert!(parse_jaguar_input(&invalid).is_err(), "{invalid}");
    }
}

#[test]
fn ball_stick_rejects_truncated_counts_and_bad_rows() {
    use crate::{parse_ball_stick, write_ball_stick};
    let source = "water\n1\nO 0 0 0\n";
    for invalid in [
        "".to_string(),
        "water\n".into(),
        "water\nno\n".into(),
        source.replace("\n1\n", "\n0\n"),
        source.replace("O 0 0 0", "X# 0 0 0"),
        source.replace("O 0 0 0", "O 0 no 0"),
    ] {
        assert!(parse_ball_stick(&invalid).is_err(), "{invalid}");
    }
    let mut doc = parse_ball_stick(source).unwrap();
    doc.title.push('\n');
    assert!(write_ball_stick(&doc).is_err());
}

#[test]
fn reaction_rejects_dangling_references_bad_counts_and_conditions() {
    use crate::parse_cml_reaction_geometry;
    let source = r#"<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reaction><reactantList><reactant count="1"><molecule ref="m1"/></reactant></reactantList></reaction></cml>"#;
    assert!(parse_cml_reaction_geometry(source).is_ok());
    for invalid in [
        source.replace("ref=\"m1\"", "ref=\"missing\""),
        source.replace("count=\"1\"", "count=\"1e100\""),
        source.replace("count=\"1\"", "count=\"0\""),
        source.replace("count=\"1\"", "count=\"1.5\""),
        source.replace("<reaction>", "<reaction><conditionList/>"),
        source.replace("<reaction>", "<reaction><conditionList><scalar title=\"\">value</scalar></conditionList>"),
        source.replace("<reaction>", "<reaction><conditionList><scalar units=\"missing:unit\" title=\"temperature\">20</scalar></conditionList>"),
        source.replace("<molecule id=\"m1\">", "<molecule>"),
        source.replace("<molecule id=\"m1\">", "<molecule id=\"m1\" ref=\"m2\">"),
    ] { assert!(parse_cml_reaction_geometry(&invalid).is_err(), "{invalid}"); }
}
