use chematic_mol::{parse_pubchem_json, write_pubchem_json};
use serde_json::Value;

fn remove_axes(compound: &mut Value) {
    if let Some(sets) = compound.get_mut("coords").and_then(Value::as_array_mut) {
        for set in sets {
            if let Some(conformers) = set.get_mut("conformers").and_then(Value::as_array_mut) {
                for conformer in conformers {
                    if let Some(object) = conformer.as_object_mut() {
                        for axis in ["x", "y", "z"] {
                            object.remove(axis);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn edits_real_pubchem_coordinates_without_losing_compound_metadata() {
    // Public PubChem PUG REST records retrieved 2026-12-02.
    let fixtures = [
        (702, 9, false, include_str!("data/pubchem-cid702-3d.json")),
        (
            2519,
            24,
            false,
            include_str!("data/pubchem-cid2519-3d.json"),
        ),
        (5950, 13, true, include_str!("data/pubchem-cid5950-2d.json")),
    ];
    for (cid, atom_count, two_d, input) in fixtures {
        let mut records = parse_pubchem_json(input).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].cid, Some(cid));
        assert_eq!(records[0].atoms.len(), atom_count);
        assert_eq!(records[0].conformers.len(), 1);
        assert_eq!(records[0].conformers[0].two_d, two_d);
        if cid == 5950 {
            assert!(!records[0].source["stereo"].as_array().unwrap().is_empty());
        }
        let untouched_positions = records[0].conformers[0].positions.clone();
        records[0].conformers[0].positions[0][0] += 0.125;
        let output = write_pubchem_json(&records).unwrap();
        let again = parse_pubchem_json(&output).unwrap();
        assert_eq!(
            again[0].conformers[0].positions,
            records[0].conformers[0].positions
        );
        assert_eq!(
            &again[0].conformers[0].positions[1..],
            &untouched_positions[1..]
        );
        let original: Value = serde_json::from_str(input).unwrap();
        let result: Value = serde_json::from_str(&output).unwrap();
        let mut before = original["PC_Compounds"][0].clone();
        let mut after = result["PC_Compounds"][0].clone();
        remove_axes(&mut before);
        remove_axes(&mut after);
        assert_eq!(before, after, "compound metadata changed for CID {cid}");
        if two_d {
            records[0].conformers[0].positions[0][2] = 1.0;
            assert!(write_pubchem_json(&records).is_err());
        }
    }
}

#[test]
fn edits_multiple_conformers_in_one_set_without_changing_stereo_or_metadata() {
    // The compound and stereo fields are from PubChem CID 5950. The second
    // conformer is a synthetic copy used to exercise one-set ordering.
    let mut source: Value =
        serde_json::from_str(include_str!("data/pubchem-cid5950-2d.json")).unwrap();
    let compound = &mut source["PC_Compounds"][0];
    assert!(!compound["stereo"].as_array().unwrap().is_empty());
    let conformers = compound["coords"][0]["conformers"].as_array_mut().unwrap();
    let mut second = conformers[0].clone();
    let old_x = second["x"][0].as_f64().unwrap();
    second["x"][0] = serde_json::json!(old_x + 10.0);
    conformers.push(second);
    let source_text = serde_json::to_string(&source).unwrap();
    let mut records = parse_pubchem_json(&source_text).unwrap();
    assert_eq!(records[0].conformers.len(), 2);
    let untouched_first = records[0].conformers[0].positions[1];
    let untouched_second = records[0].conformers[1].positions[1];
    records[0].conformers[0].positions[0][0] += 0.25;
    records[0].conformers[1].positions[0][1] -= 0.5;
    let output = write_pubchem_json(&records).unwrap();
    let reread = parse_pubchem_json(&output).unwrap();
    assert_eq!(reread[0].conformers, records[0].conformers);
    assert_eq!(reread[0].conformers[0].positions[1], untouched_first);
    assert_eq!(reread[0].conformers[1].positions[1], untouched_second);
    let result: Value = serde_json::from_str(&output).unwrap();
    let mut before = source["PC_Compounds"][0].clone();
    let mut after = result["PC_Compounds"][0].clone();
    remove_axes(&mut before);
    remove_axes(&mut after);
    assert_eq!(before, after);
}
