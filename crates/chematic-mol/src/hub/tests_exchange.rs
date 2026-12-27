//! `mae`, RDKit JSON and SELFIES. The molecules are our own.

use super::*;

fn read(format: &str, text: &str) -> Vec<HubStructure> {
    hub_read(format, text, &HubOptions::default()).unwrap_or_else(|e| panic!("{format}: {e}"))
}

fn convert(text: &str, from: &str, to: &str) -> String {
    hub_convert(text, from, to, &HubOptions::default())
        .unwrap_or_else(|e| panic!("{from}->{to} {text:?}: {e}"))
}

fn fails(format: &str, text: &str, part: &str) {
    let e = hub_read(format, text, &HubOptions::default())
        .err()
        .unwrap_or_else(|| panic!("{format} accepted {text:?}"))
        .to_string();
    assert!(e.contains(part), "{format} {text:?}: {e}");
}

/// Chiral centres, double bonds, ring systems, charges, isotopes and salts.
const SMILES: [&str; 14] = [
    "C[C@H](N)C(=O)O",
    "C[C@@H](N)C(=O)O",
    "C/C=C/C",
    "C/C=C\\C",
    "C[S@](=O)CC",
    "c1ccc2c(c1)[nH]cc2",
    "[13CH3]C#N",
    "C[N+](C)(C)CCO.[Cl-]",
    "O=S(=O)([O-])c1ccccc1",
    "C[C@H]1CC[C@@H](C)CC1",
    "OC(=O)/C=C/C=C/c1ccccc1",
    "[2H]OC1CCCC1",
    "N[C@@H](CS)C(=O)O",
    "Br[C@](F)(Cl)I",
];

fn canonical(smiles: &str) -> String {
    let m = chematic_smiles::parse(smiles.split_whitespace().next().unwrap()).unwrap();
    chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(&m))
}

#[test]
fn graphs_survive_each_format() {
    for format in ["mae", "rdjson", "selfies"] {
        for smiles in SMILES {
            let written = convert(smiles, "smi", format);
            let back = convert(&written, format, "smi");
            assert_eq!(
                canonical(&back),
                canonical(smiles),
                "{format} {smiles}\n{written}"
            );
        }
    }
}

#[test]
fn mae_keeps_title_charges_and_properties() {
    let mae = "{ s_m_m2io_version ::: 2.0.0 }\n\
        # a comment #\n\
        p_m_ct { i_a ::: 1 }\n\
        f_m_ct {\n s_m_title\n r_user_score\n s_user_note\n :::\n \"two \\\"ions\\\"\"\n 1.5\n <>\n\
        m_atom[2] {\n # First column is atom index #\n i_m_atomic_number\n r_m_x_coord\n r_m_y_coord\n r_m_z_coord\n i_m_formal_charge\n r_m_charge1\n :::\n\
        1 11 0.0 0.0 0.0 1 0.9\n 2 17 2.5 0.0 1.0 -1 -0.9\n :::\n }\n\
        m_bond[2] {\n i_m_from\n i_m_to\n i_m_order\n :::\n 1 1 2 0\n 2 2 1 0\n :::\n }\n}\n";
    let s = &read("mae", mae)[0];
    assert_eq!(s.title, "two \"ions\"");
    assert_eq!(s.atomic_numbers, [11, 17]);
    assert_eq!(s.partial_charges.as_deref(), Some(&[0.9, -0.9][..]));
    assert_eq!(s.properties, [("r_user_score".into(), "1.5".into())]);
    assert!(!s.two_dimensional);
    let out = hub_write("mae", std::slice::from_ref(s), &HubOptions::default()).unwrap();
    let back = &read("mae", &out)[0];
    assert_eq!(back.title, s.title);
    assert_eq!(back.partial_charges, s.partial_charges);
    assert_eq!(back.properties, s.properties);
}

#[test]
fn mae_labels_and_drawings_give_stereo() {
    // A flat record: the geometry gives E/Z, the label chirality.
    let out = convert("C[C@H](N)O", "smi", "mae");
    assert!(out.contains("s_st_Chirality_1"), "{out}");
    let out = convert("F/C=C/F", "smi", "mae");
    assert!(out.contains("s_st_EZ_1"), "{out}");
    assert_eq!(
        canonical(&convert(&out, "mae", "smi")),
        canonical("F/C=C/F")
    );
    let dummy = convert("*CO", "smi", "mae");
    assert!(dummy.contains(" -2 "), "{dummy}");
    assert!(convert(&dummy, "mae", "smi").contains('*'));
}

#[test]
fn mae_refuses_broken_input() {
    let head = "f_m_ct { s_m_title ::: t ";
    fails("mae", "f_m_ct { s_m_title ::: \"t", "unterminated");
    fails("mae", "f_m_ct { s_m_title ::: ", "inside a block");
    fails("mae", "f_m_ct s_m_title", "expected '{'");
    fails("mae", &format!("{head} }}"), "without m_atom");
    fails("mae", &format!("{head} m_atom ( }}"), "expected '{'");
    fails(
        "mae",
        &format!("{head} m_atom[x] {{ ::: ::: }} }}"),
        "block size",
    );
    let atoms = |rows: &str, n: usize| {
        format!(
            "{head} m_atom[{n}] {{ i_m_atomic_number r_m_x_coord r_m_y_coord r_m_z_coord \
             ::: {rows} ::: }} }}"
        )
    };
    fails("mae", &atoms("", 0), "without atoms");
    fails("mae", &atoms("1 6 0 0 0", 2), "declares 2 rows");
    fails("mae", &atoms("1 200 0 0 0", 1), "no element");
    fails("mae", &atoms("1 6 NaN 0 0", 1), "non-finite");
    fails("mae", &atoms("1 6 <> 0 0", 1), "coordinate");
    let bonded = |row: &str| {
        format!(
            "{head} m_atom[2] {{ i_m_atomic_number r_m_x_coord r_m_y_coord r_m_z_coord \
             ::: 1 6 0 0 0 2 6 1.5 0 0 ::: }} \
             m_bond[1] {{ i_m_from i_m_to i_m_order ::: {row} ::: }} }}"
        )
    };
    fails("mae", &bonded("1 1 3 1"), "out of range");
    fails("mae", &bonded("1 1 2 7"), "bond order");
    fails("mae", &bonded("1 1 1 1"), "mae:");
}

#[test]
fn rdjson_reads_commonchem_defaults_groups_and_conformers() {
    let text = r#"{"commonchem":{"version":10},
        "defaults":{"atom":{"z":6,"impHs":0},"bond":{"bo":1}},
        "molecules":[{"name":"x","atoms":[{"impHs":3},{"impHs":1,"stereo":"cw"},
        {"z":7,"impHs":2},{"z":8,"impHs":1},{"z":0}],
        "bonds":[{"atoms":[0,1]},{"atoms":[1,2]},{"atoms":[1,3]},{"atoms":[3,4],"bo":21}],
        "stereoGroups":[{"type":"or","id":1,"atoms":[1]},{"type":"and","atoms":[1]},{"type":"abs","atoms":[1]}],
        "conformers":[{"dim":2,"coords":[[0,0],[1,0],[2,0],[1,1],[1,2]]}],
        "properties":{"n":3}}]}"#;
    let s = &read("rdjson", text)[0];
    assert_eq!(s.title, "x");
    assert_eq!(s.atomic_numbers, [6, 6, 7, 8, 0]);
    assert!(s.two_dimensional);
    assert_eq!(s.properties, [("n".into(), "3".into())]);
    let m = s.molecule.as_ref().unwrap();
    assert_eq!(m.stereo_groups().len(), 3);
    let out = hub_write("rdjson", std::slice::from_ref(s), &HubOptions::default()).unwrap();
    for part in [
        "\"or\"",
        "\"and\"",
        "\"abs\"",
        "\"cw\"",
        "\"dim\":2",
        "\"z\":0",
    ] {
        assert!(out.contains(part), "{part}: {out}");
    }
    assert_eq!(read("rdjson", &out)[0].atomic_numbers, s.atomic_numbers);
}

#[test]
fn rdjson_writes_radicals_bond_kinds_and_3d() {
    let out = convert("[CH2]C#C[NH3+]", "smi", "rdjson");
    assert!(out.contains("\"nRad\":1"), "{out}");
    assert!(convert(&out, "rdjson", "smi").contains('#'));
    let xyz = "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n";
    let out = convert(xyz, "xyz", "rdjson");
    assert!(out.contains("\"dim\":3"), "{out}");
    let aromatic = r#"{"rdkitjson":{"version":12},"molecules":[{"atoms":[{},{},{}],
        "bonds":[{"atoms":[0,1],"bo":12},{"atoms":[1,2],"bo":4},{"atoms":[0,2],"bo":17}]}]}"#;
    assert_eq!(read("rdjson", aromatic)[0].atomic_numbers, [6, 6, 6]);
}

#[test]
fn rdjson_refuses_broken_input() {
    let one = |body: &str| format!(r#"{{"rdkitjson":{{"version":12}},"molecules":[{body}]}}"#);
    fails("rdjson", "[", "rdjson:");
    fails("rdjson", "{}", "version header");
    fails(
        "rdjson",
        r#"{"rdkitjson":{"version":99}}"#,
        "unsupported version",
    );
    fails("rdjson", &one("{}"), "without atoms");
    fails("rdjson", &one(r#"{"atoms":[{"z":200}]}"#), "no element");
    fails("rdjson", &one(r#"{"atoms":[{"z":"C"}]}"#), "not an integer");
    fails("rdjson", &one(r#"{"atoms":[{"chg":999}]}"#), "charge");
    fails("rdjson", &one(r#"{"atoms":[{"impHs":-1}]}"#), "hydrogen");
    fails("rdjson", &one(r#"{"atoms":[{"isotope":-1}]}"#), "isotope");
    let two = |rest: &str| one(&format!(r#"{{"atoms":[{{}},{{}}],{rest}}}"#));
    fails("rdjson", &two(r#""bonds":[{"atoms":[0]}]"#), "two atoms");
    fails(
        "rdjson",
        &two(r#""bonds":[{"atoms":[0,9]}]"#),
        "out of range",
    );
    fails(
        "rdjson",
        &two(r#""bonds":[{"atoms":[0,1],"bo":9}]"#),
        "bond type",
    );
    fails("rdjson", &two(r#""bonds":[{"atoms":[0,0]}]"#), "rdjson:");
    fails(
        "rdjson",
        &two(r#""bonds":[{"atoms":[0,1],"stereo":"cis"}]"#),
        "two stereo atoms",
    );
    fails(
        "rdjson",
        &two(r#""stereoGroups":[{"type":"x"}]"#),
        "stereo group",
    );
    fails(
        "rdjson",
        &two(r#""conformers":[{"coords":[[0,0]]}]"#),
        "conformer",
    );
}

/// Strings and SMILES from the `selfies` package 2.2.0.
#[test]
fn selfies_decodes_like_the_reference() {
    for (selfies, smiles) in [
        ("[C][=C][F]", "C=CF"),
        ("[C][=C][C][=C][C][=C][Ring1][=Branch1]", "C1=CC=CC=C1"),
        ("[C][C][Branch1][C][O][=O]", "CC(O)=O"),
        ("[C][C][O][Ring1][Ring1]", "C1CO1"),
        (
            "[N][C@@H1][Branch1][C][C][C][=Branch1][C][=O][O]",
            "N[C@@H1](C)C(=O)O",
        ),
        ("[F][/C][=C][/F]", "F/C=C/F"),
        ("[nop][C][epsilon].[Na+1].[Cl-1]", "C.[Na+1].[Cl-1]"),
        ("[C][C][C][=Ring1][C]", "CC#C"),
        ("[C][#C][#C]", "C#CC"),
        ("[C][Ring1][C]", "C"),
        ("[Branch1][C][C][O]", "CCO"),
    ] {
        let out = convert(selfies, "selfies", "smi");
        assert_eq!(canonical(&out), canonical(smiles), "{selfies} -> {out}");
    }
}

#[test]
fn selfies_names_lines_and_refusals() {
    let s = read("selfies", "# note\n[C][O]  methanol here\n\n[C]\n");
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].title, "methanol here");
    let out = hub_write("selfies", &s, &HubOptions::default()).unwrap();
    assert_eq!(out, "[C][O]\tmethanol here\n[C]\n");
    for (text, part) in [
        ("C", "malformed"),
        ("[C][O", "malformed"),
        ("[Xx]", "invalid symbol"),
        ("[CH9]", "invalid symbol"),
        ("[C][Branch9]", "invalid symbol"),
        ("[C][Ring9]", "invalid symbol"),
        ("[C+0]", "invalid symbol"),
    ] {
        fails("selfies", text, part);
    }
    let nested = "[C]".to_string() + &"[Branch3][P][P][P][C]".repeat(600);
    fails("selfies", &nested, "too deeply");
    for smiles in ["[Fe](Cl)(Cl)(Cl)(Cl)(Cl)(Cl)(Cl)(Cl)Cl", "*C"] {
        let e = hub_convert(smiles, "smi", "selfies", &HubOptions::default());
        assert!(e.is_err(), "{smiles}");
    }
}

#[test]
fn formats_are_detected() {
    let mae = convert("CO", "smi", "mae");
    assert_eq!(hub_detect_format(None, &mae), Some("mae"));
    let json = convert("CO", "smi", "rdjson");
    assert_eq!(hub_detect_format(None, &json), Some("rdjson"));
    assert_eq!(hub_detect_format(Some("a.selfies"), "[C]"), Some("selfies"));
}

#[test]
fn mae_odd_blocks_labels_and_properties() {
    let atoms = "m_atom[2] { i_m_atomic_number r_m_x_coord r_m_y_coord r_m_z_coord \
                 ::: 1 6 0 0 0 2 6 1.5 0 0 ::: }";
    // An empty names list before `:::`, a nested block and useless labels.
    let text = format!(
        "f_m_ct {{ s_st_Chirality_1 s_st_Chirality_2 s_st_EZ_1 s_st_EZ_2 ::: \
         1_X_2 9_R_1 1_2_E 1_2_1_2_Q {atoms} p_extra {{ ::: inner {{ ::: }} }} }}"
    );
    assert_eq!(read("mae", &text)[0].atomic_numbers, [6, 6]);
    let deep = "f_m_ct { ::: ".to_string() + &"a { ::: ".repeat(12);
    fails("mae", &deep, "too deeply");
    fails(
        "mae",
        "f_m_ct { ::: m_atom[1] { a ::: 1 2 ::: x }",
        "not closed",
    );

    let mut s = read("mae", &format!("f_m_ct {{ ::: {atoms} }}")).remove(0);
    s.properties.push(("my key".into(), "a \"b\"".into()));
    let out = hub_write("mae", std::slice::from_ref(&s), &HubOptions::default()).unwrap();
    assert!(out.contains("s_user_my_key"), "{out}");
    s.positions.as_mut().unwrap().pop();
    let e = hub_write("mae", &[s], &HubOptions::default()).unwrap_err();
    assert!(e.to_string().contains("coordinates"), "{e}");
}

#[test]
fn bond_kinds_between_formats() {
    let json = |bo: u8| {
        format!(
            r#"{{"rdkitjson":{{"version":12}},"molecules":[{{"atoms":[{{"z":42}},{{"z":42}}],
            "bonds":[{{"atoms":[0,1],"bo":{bo}}}]}}]}}"#
        )
    };
    for bo in [3, 4, 17, 21] {
        let out = convert(&json(bo), "rdjson", "rdjson");
        assert!(out.contains(&format!("\"bo\":{bo}")), "{bo}: {out}");
    }
    let e = hub_convert(&json(4), "rdjson", "mae", &HubOptions::default());
    assert!(e.unwrap_err().to_string().contains("cannot write"));
    let e = hub_convert(&json(4), "rdjson", "selfies", &HubOptions::default());
    assert!(e.is_err());
    let out = convert(&json(21), "rdjson", "mae");
    assert!(out.contains(" 1 2 0\n"), "{out}");
    // Three-coordinate centre with a lone pair, and a bad conformer row.
    let out = convert("C[S@](=O)c1ccccc1", "smi", "rdjson");
    assert!(out.contains("\"cw\"") || out.contains("\"ccw\""), "{out}");
    fails(
        "rdjson",
        r#"{"rdkitjson":{"version":12},"molecules":[{"atoms":[{}],"conformers":[{"coords":[[0]]}]}]}"#,
        "conformer",
    );
    fails(
        "rdjson",
        r#"{"rdkitjson":{"version":12},"molecules":[{"atoms":[{},{}],"stereoGroups":[{"type":"or","atoms":[7]}]}]}"#,
        "out of range",
    );
}

#[test]
fn selfies_charged_atoms_rings_and_branches() {
    for symbol in [
        "[B]", "[B+1]", "[B-1]", "[O+1]", "[N-1]", "[C+1]", "[C-1]", "[P]", "[P+1]", "[P-1]",
        "[S+1]", "[S-1]", "[Si]", "[=Se]",
    ] {
        let smiles = convert(&format!("[C]{symbol}[C]"), "selfies", "smi");
        assert!(!smiles.is_empty(), "{symbol}");
    }
    for (selfies, smiles) in [
        ("[C][C][C][C][#Ring1][Ring2]", "C#1CCC#1"),
        ("[C][C][C][C][C][C][-/Ring1][=Branch1]", "C1CCCCC1"),
        ("[C][#Branch1][C][N][C]", "CCN"),
        // A ring symbol and an atom with no bonds left.
        ("[F][Ring1][C]", "F"),
        ("[C][=O][Ring1][C]", "C=O"),
    ] {
        let out = convert(selfies, "selfies", "smi");
        assert_eq!(canonical(&out), canonical(smiles), "{selfies} -> {out}");
    }
    // Twelve rings need `%nn`; more than 99 are refused.
    let ring = "[C][C][C][Ring1][Ring1]";
    assert!(convert(&ring.repeat(12), "selfies", "smi").contains('%'));
    fails("selfies", &ring.repeat(101), "99 ring");
}

#[test]
fn selfies_encodes_smiles_spellings() {
    for smiles in [
        "[NH4+].[O-]C=O",
        "[O-2].[Fe+2]",
        "[C@@]12(F)CCCC[C@H]1CCC2",
        "C%10CCCCC%10",
        "F/C=C1\\CCC[C@H]1O",
    ] {
        let out = convert(smiles, "smi", "selfies");
        let back = convert(&out, "selfies", "smi");
        assert_eq!(canonical(&back), canonical(smiles), "{smiles} {out}");
    }
}

#[test]
fn selfies_ring_merges_and_ring_stereo() {
    // Two ring symbols between one pair raise the bond order.
    let ring = "[C][C][C][C][Ring1][Ring2][Ring1][Ring2]";
    let out = convert(ring, "selfies", "smi");
    assert_eq!(canonical(&out), canonical("C=1CCC=1"), "{out}");
    fails("selfies", "[C][C][=-Ring1][C]", "invalid symbol");
    // A ring closure carrying a direction, and ring bonds on a stereocentre.
    for smiles in [
        "C/C=C1\\CCCCC1=O",
        "F/C=C/1CCCCCCC1",
        "C(\\F)=C1/CCCCCCC/1",
        "[C@]1(F)(Cl)CCCC1C",
        "C1CC[C@]2(F)CCC1C2",
    ] {
        let out = convert(smiles, "smi", "selfies");
        let back = convert(&out, "selfies", "smi");
        assert_eq!(canonical(&back), canonical(smiles), "{smiles} {out}");
    }
}

#[test]
fn selfies_encoder_reads_smiles_it_did_not_write() {
    let encode = super::selfies::encode;
    assert_eq!(encode("C%10CC%10").unwrap(), encode("C1CC1").unwrap());
    assert_eq!(encode("[CH3:7][O-]").unwrap(), "[CH3][O-1]");
    assert_eq!(encode("[Fe+++]").unwrap(), "[Fe+3]");
    for smiles in ["C(", "C1CC", "", "C$C", "(C)"] {
        assert!(encode(smiles).is_err(), "{smiles:?}");
    }
}
