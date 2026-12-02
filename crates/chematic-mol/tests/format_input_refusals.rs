//! Input-size and header refusals shared by the text and XML format readers.

use chematic_mol::{
    parse_adf_input, parse_ball_stick, parse_crk, parse_feat, parse_macromodel, parse_pcmodel,
    parse_pqs,
};

#[test]
fn readers_refuse_inputs_over_the_byte_limit() {
    let oversized = " ".repeat(16 * 1024 * 1024 + 1);
    assert!(parse_adf_input(&oversized).is_err());
    assert!(parse_ball_stick(&oversized).is_err());
    assert!(parse_crk(&oversized).is_err());
    assert!(parse_feat(&oversized).is_err());
    assert!(parse_macromodel(&oversized).is_err());
    assert!(parse_pcmodel(&oversized).is_err());
    assert!(parse_pqs(&oversized).is_err());
}

#[test]
fn readers_refuse_bad_headers() {
    assert!(parse_feat("0\ntitle\n").is_err());
    assert!(parse_feat("100001\ntitle\n").is_err());
    assert!(parse_pqs("NAME=water\nGEOM=PQS\n").is_err());
    assert!(parse_macromodel(" 0 title\n").is_err());
    assert!(parse_adf_input("TITLE bad\u{7}\nCHARGE 0 0\n").is_err());
    assert!(parse_adf_input("TITLE ok\nCHARGE 0\n").is_err());
    assert!(parse_crk(
        r#"<Property Type="DiagramStructure"><Structure2D><Group/><Group/></Structure2D></Property>"#
    )
    .is_err());
}

#[test]
fn writers_refuse_records_without_atoms() {
    let title = String::from("empty");
    assert!(
        chematic_mol::write_feat(&chematic_mol::FeatRecord {
            title: title.clone(),
            atoms: Vec::new()
        })
        .is_err()
    );
    assert!(
        chematic_mol::write_pqs(&chematic_mol::PqsInput {
            title: title.clone(),
            atoms: Vec::new()
        })
        .is_err()
    );
    assert!(
        chematic_mol::write_pcmodel(&chematic_mol::PcmodelRecord {
            title: title.clone(),
            atoms: Vec::new()
        })
        .is_err()
    );
    assert!(
        chematic_mol::write_ball_stick(&chematic_mol::BallStickRecord {
            title,
            atoms: Vec::new()
        })
        .is_err()
    );
}

#[test]
fn writers_refuse_invalid_atoms_and_oversized_connectivity() {
    use chematic_mol::{BallStickAtom, BallStickRecord, PcmodelAtom, PcmodelBond, PcmodelRecord};
    let pcmodel = |atom_type: u32, bonds: Vec<PcmodelBond>| PcmodelRecord {
        title: "x".into(),
        atoms: vec![PcmodelAtom {
            atom_type,
            position: [0.0; 3],
            bonds,
            partial_charge: 0.0,
        }],
    };
    assert!(chematic_mol::write_pcmodel(&pcmodel(0, Vec::new())).is_err());
    let many_bonds = vec![PcmodelBond { atom: 1, order: 1 }; 1_000_001];
    assert!(chematic_mol::write_pcmodel(&pcmodel(1, many_bonds)).is_err());
    let ball_stick = BallStickRecord {
        title: "x".into(),
        atoms: vec![BallStickAtom {
            atomic_number: 6,
            position: [0.0; 3],
            neighbors: vec![1; 1_000_001],
        }],
    };
    assert!(chematic_mol::write_ball_stick(&ball_stick).is_err());
    let feat = chematic_mol::FeatRecord {
        title: "bad\ntitle".into(),
        atoms: Vec::new(),
    };
    assert!(chematic_mol::write_feat(&feat).is_err());
}

#[test]
fn more_readers_refuse_inputs_over_the_byte_limit() {
    let oversized = " ".repeat(16 * 1024 * 1024 + 1);
    assert!(chematic_mol::parse_cacao(&oversized).is_err());
    assert!(chematic_mol::parse_dalton_input(&oversized).is_err());
    assert!(chematic_mol::parse_jaguar_input(&oversized).is_err());
    assert!(chematic_mol::parse_mdff_labeled(&oversized).is_err());
    assert!(chematic_mol::parse_pos(&oversized).is_err());
    assert!(chematic_mol::parse_qchem_input(&oversized).is_err());
}

#[test]
fn jaguar_writer_refuses_inconsistent_records() {
    use chematic_mol::{JaguarAtom, JaguarInput, write_jaguar_input};
    let oxygen = JaguarInput {
        title: None,
        atom_labels: None,
        charge: 0,
        multiplicity: 1,
        atoms: vec![JaguarAtom {
            atomic_number: 8,
            position: [0.0; 3],
        }],
    };
    assert!(write_jaguar_input(&oxygen).is_ok());
    let mut empty = oxygen.clone();
    empty.atoms.clear();
    assert!(write_jaguar_input(&empty).is_err());
    let mut labels = oxygen.clone();
    labels.atom_labels = Some(vec!["O1".into(), "O2".into()]);
    assert!(write_jaguar_input(&labels).is_err());
    let mut doublet = oxygen.clone();
    doublet.multiplicity = 2;
    assert!(write_jaguar_input(&doublet).is_err());
    let mut nan = oxygen;
    nan.atoms[0].position[0] = f64::NAN;
    assert!(write_jaguar_input(&nan).is_err());
}

#[test]
fn qchem_refuses_invalid_records_and_sections() {
    use chematic_mol::{QchemAtom, QchemInput, parse_qchem_input, write_qchem_input};
    let water = QchemInput {
        charge: 0,
        multiplicity: 1,
        atoms: vec![QchemAtom {
            atomic_number: 8,
            position: [0.0; 3],
        }],
        comment: None,
        rem: vec!["method hf".into()],
    };
    let text = write_qchem_input(&water).unwrap();
    let mut singlet_zero = water.clone();
    singlet_zero.multiplicity = 0;
    assert!(write_qchem_input(&singlet_zero).is_err());
    let mut comment = water;
    comment.comment = Some(vec!["costs $5".into()]);
    assert!(write_qchem_input(&comment).is_err());
    assert!(parse_qchem_input(&text.replacen("$end", "$rem", 1)).is_err());
    assert!(parse_qchem_input(&format!("{text}$comment\nopen\n")).is_err());
}

#[test]
fn macromodel_writer_refuses_records_without_atoms() {
    let record = chematic_mol::MacroModelRecord {
        header_rest: String::new(),
        atoms: Vec::new(),
    };
    assert!(chematic_mol::write_macromodel(&record).is_err());
}

#[test]
fn geometry_readers_and_writers_refuse_inconsistent_headers() {
    assert!(chematic_mol::write_adf_atoms(&[]).is_err());
    assert!(chematic_mol::write_molpro_geometry(&[]).is_err());
    let dalton = include_str!("data/dalton-openbabel-ethanol.mol");
    let unknown = dalton.replacen("AtomTypes=", "Foo=1 AtomTypes=", 1);
    assert_ne!(unknown, dalton);
    assert!(chematic_mol::parse_dalton_input(&unknown).is_err());
    let mdff = "3\ncustom\n4 0 0\n1 5 0\n0 1 6\n2\nA O1\n1 1\nCartesian\nA 1 2 3 0.1 0.2 0.3 -1 -2 -3\nO1 4 5 6 1 2 3 4 5 6\nO1 7 8 9 7 8 9 10 11 12\n";
    assert!(chematic_mol::parse_mdff_labeled(mdff).is_err());
}

#[test]
fn crk_and_feat_writers_refuse_invalid_atoms() {
    let crk = chematic_mol::CrkRecord {
        is_3d: true,
        charge: 0,
        spin: 1,
        atoms: Vec::new(),
        bonds: Vec::new(),
    };
    assert!(chematic_mol::write_crk(&crk).is_err());
    let feat = chematic_mol::FeatRecord {
        title: "x".into(),
        atoms: vec![chematic_mol::FeatAtom {
            atomic_number: 0,
            position: [0.0; 3],
        }],
    };
    assert!(chematic_mol::write_feat(&feat).is_err());
}

#[test]
fn dalton_and_jaguar_refuse_bad_atom_fields() {
    let dalton = include_str!("data/dalton-openbabel-ethanol.mol");
    let empty_charge = dalton.replacen("Charge=8.0 Atoms=1", "Charge= Atoms=1", 1);
    assert!(chematic_mol::parse_dalton_input(&empty_charge).is_err());
    let mut record = chematic_mol::parse_dalton_input(dalton).unwrap();
    let mut nan = record.clone();
    nan.atom_types[0].atoms[0].position[0] = f64::NAN;
    assert!(chematic_mol::write_dalton_input(&nan).is_err());
    record.atom_types[0].atoms[0].label = "bad label".into();
    assert!(chematic_mol::write_dalton_input(&record).is_err());
    let labelled = chematic_mol::JaguarInput {
        title: None,
        atom_labels: Some(vec![String::new()]),
        charge: 0,
        multiplicity: 1,
        atoms: vec![chematic_mol::JaguarAtom {
            atomic_number: 8,
            position: [0.0; 3],
        }],
    };
    assert!(chematic_mol::write_jaguar_input(&labelled).is_err());
}

#[test]
fn pcmodel_and_macromodel_headers_and_rows() {
    let pcm = include_str!("data/pcmodel-openbabel-ethene.pcm");
    let untitled = pcm.replacen("{PCM ethene\n", "{PCM\n", 1);
    assert_eq!(chematic_mol::parse_pcmodel(&untitled).unwrap().title, "");
    assert!(chematic_mol::parse_pcmodel(&pcm.replacen("ATOMTYPES 1", "ATOMTYPES 2", 1)).is_err());
    let mmd = include_str!("data/macromodel-openbabel-ethene.mmd");
    let long_row: String = mmd
        .lines()
        .enumerate()
        .map(|(i, line)| {
            if i == 1 {
                format!("{line} 9\n")
            } else {
                format!("{line}\n")
            }
        })
        .collect();
    assert!(chematic_mol::parse_macromodel(mmd).is_ok());
    assert!(chematic_mol::parse_macromodel(&long_row).is_err());
}

#[test]
fn truncated_headers_and_bad_values_name_the_missing_card() {
    let pqs = include_str!("data/pqs-openbabel-water.pqs");
    let message = |text: &str| parse_pqs(text).unwrap_err();
    assert!(message("TEXT water\nGEOM=PQS\n").contains("missing TEXT card"));
    assert!(message("TEXT=water\nGEOM PQS\n").contains("missing GEOM card"));
    assert!(message(&pqs.replace("0.960000", "0.9x")).contains("invalid coordinate"));

    let adf = |text: &str| parse_adf_input(text).unwrap_err();
    assert!(adf("TITLE t\n").contains("missing CHARGE"));
    assert!(adf("TITLE t\nCHARGE 0 0\n").contains("missing atom-count header"));
    assert!(adf("TITLE t\nCHARGE 0 0\nNumber of atoms\n").contains("missing atom count"));
    assert!(adf("TITLE t\nCHARGE 0 0\nNumber of atoms\n1\n").contains("missing ATOMS"));
}
