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
