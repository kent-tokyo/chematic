//! Damaged copies of small files in many formats are each read or refused as
//! recorded, and what is read can be written again as recorded. The inputs
//! were chosen by line coverage from mutated writer output and test fixtures.
//!
//! Each line of the data file is `[format, expected, text]`. `expected` is
//! `ERR`, or the number of structures and atoms followed by `+` or `-` for
//! writing them as SMILES, MOL, XYZ, PDB, CML, CIF and MOL2.

use chematic_mol::hub::{HubFrames, HubOptions, hub_read, hub_write};

fn outcome(format: &str, text: &str) -> String {
    let options = HubOptions::default();
    let every_frame = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let _ = hub_read(format, text, &every_frame);
    let Ok(structures) = hub_read(format, text, &options) else {
        return "ERR".to_string();
    };
    let atoms: usize = structures.iter().map(|s| s.atom_count()).sum();
    let mut outcome = format!("{} {atoms}", structures.len());
    for target in ["smi", "mol", "xyz", "pdb", "cml", "cif", "mol2"] {
        let written = hub_write(target, &structures, &options).is_ok();
        outcome.push(if written { '+' } else { '-' });
    }
    outcome
}

#[test]
fn damaged_inputs_are_read_or_refused_as_recorded() {
    let mut wrong = Vec::new();
    for (number, row) in include_str!("data/hub_damaged_inputs.jsonl")
        .lines()
        .enumerate()
    {
        let (format, expected, text): (String, String, String) =
            serde_json::from_str(row).expect("row");
        let found = outcome(&format, &text);
        if found != expected {
            wrong.push(format!(
                "line {}: {format}: {found}, not {expected}",
                number + 1
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
