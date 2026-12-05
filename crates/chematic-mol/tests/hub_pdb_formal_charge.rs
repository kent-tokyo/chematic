use chematic_core::AtomIdx;
use chematic_mol::{HubFrames, HubOptions, hub_convert, hub_read, hub_write};

const PDB: &str = include_str!("../../../validation/rdkit_issues/pdb-conect/sulfur.pdb");

#[test]
fn explicit_pdb_formal_charges_survive_hub_graph_and_outputs() {
    for perceive_bonds in [false, true] {
        let options = HubOptions {
            perceive_bonds,
            ..Default::default()
        };
        let frames = hub_read("pdb", PDB, &options).unwrap();
        assert_eq!(
            frames[0].formal_charges,
            Some(vec![None, None, None, Some(-1), Some(-1), None])
        );
        assert_eq!(
            frames[0].to_json()["formal_charges"],
            serde_json::json!([null, null, null, -1, -1, null])
        );
        let graph = frames[0].graph(&options).unwrap();
        assert_eq!(graph.atom(AtomIdx(3)).charge, -1);
        assert_eq!(graph.atom(AtomIdx(4)).charge, -1);
        let sdf = hub_write("sdf", &frames, &options).unwrap();
        let graph = hub_read("sdf", &sdf, &options).unwrap()[0]
            .molecule
            .clone()
            .unwrap();
        assert_eq!(graph.atom(AtomIdx(3)).charge, -1);
        assert_eq!(graph.atom(AtomIdx(4)).charge, -1);
        let pdb = hub_write("pdb", &frames, &options).unwrap();
        let lines: Vec<_> = pdb.lines().filter(|l| l.starts_with("HETATM")).collect();
        assert_eq!(&lines[3][78..80], "1-");
        assert_eq!(&lines[4][78..80], "1-");
    }
}

#[test]
fn invalid_pdb_charge_is_not_silently_ignored() {
    let bad = PDB.replacen(" O1-", " O+1", 1);
    assert!(hub_read("pdb", &bad, &HubOptions::default()).is_err());
}

#[test]
fn multiframe_charges_are_per_model() {
    let charged = PDB.lines().find(|l| l.contains(" O1-")).unwrap();
    let neutral = charged.replace(" O1-", " O  ");
    let input =
        format!("MODEL        1\n{charged}\nENDMDL\nMODEL        2\n{neutral}\nENDMDL\nEND\n");
    let options = HubOptions {
        frames: HubFrames::All,
        ..Default::default()
    };
    let frames = hub_read("pdb", &input, &options).unwrap();
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].formal_charges, Some(vec![Some(-1)]));
    assert_eq!(frames[1].formal_charges, None);
    let output = hub_convert(&input, "pdb", "sdf", &options).unwrap();
    let reread = hub_read("sdf", &output, &options).unwrap();
    assert_eq!(
        reread[0].molecule.as_ref().unwrap().atom(AtomIdx(0)).charge,
        -1
    );
    assert_ne!(
        reread[1].molecule.as_ref().unwrap().atom(AtomIdx(0)).charge,
        -1
    );
}

#[test]
fn mismatched_charge_vector_is_rejected() {
    let mut structures = hub_read("pdb", PDB, &HubOptions::default()).unwrap();
    structures[0].formal_charges = Some(vec![Some(1)]);
    assert!(structures[0].graph(&HubOptions::default()).is_err());
}

#[test]
fn positive_charge_is_preserved_without_bond_inference() {
    let pdb =
        "HETATM    1 NA    NA A   1       0.000   0.000   0.000  1.00  0.00          NA1+\nEND\n";
    let options = HubOptions {
        perceive_bonds: false,
        ..Default::default()
    };
    let frame = hub_read("pdb", pdb, &options).unwrap();
    assert_eq!(frame[0].formal_charges, Some(vec![Some(1)]));
    let sdf = hub_convert(pdb, "pdb", "sdf", &options).unwrap();
    let reread = hub_read("sdf", &sdf, &options).unwrap();
    assert_eq!(
        reread[0].molecule.as_ref().unwrap().atom(AtomIdx(0)).charge,
        1
    );
}

#[test]
fn filtered_alternate_location_keeps_charge_aligned() {
    let charged = PDB.lines().find(|l| l.contains(" O1-")).unwrap();
    let mut other = charged.to_owned();
    other.replace_range(16..17, "B");
    other.replace_range(78..80, "2+");
    let source = format!("{charged}\n{other}\nEND\n");
    let records = hub_read("pdb", &source, &HubOptions::default()).unwrap();
    assert_eq!(records[0].atom_count(), 1);
    assert_eq!(records[0].formal_charges, Some(vec![Some(-1)]));
}
