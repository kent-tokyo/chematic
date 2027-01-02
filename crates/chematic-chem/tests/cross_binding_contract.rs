use chematic_chem::TransformationRecord;
use serde_json::Value;

const FIXTURE: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../validation/cross_binding_contract.json"
));

#[test]
fn shared_fragment_parent_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["fragment_parent_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let (parent, _) = chematic_chem::fragment_parent(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&parent),
            case["canonical_smiles"],
            "fragment parent mismatch for {smiles}"
        );
    }
}

fn assert_parent_contract(
    document: &Value,
    section: &str,
    transform: fn(&chematic_core::Molecule) -> (chematic_core::Molecule, TransformationRecord),
) {
    let contract = &document[section];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let (parent, _) = transform(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&parent),
            case["canonical_smiles"],
            "parent mismatch for {section}/{smiles}"
        );
    }
}

#[test]
fn shared_parent_transform_contracts_match() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    assert_parent_contract(
        &document,
        "charge_parent_contract",
        chematic_chem::charge_parent,
    );
    assert_parent_contract(
        &document,
        "isotope_parent_contract",
        chematic_chem::isotope_parent,
    );
    assert_parent_contract(
        &document,
        "stereo_parent_contract",
        chematic_chem::stereo_parent,
    );
}

#[test]
fn shared_canonical_tautomer_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["canonical_tautomer_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let tautomer = chematic_chem::canonical_tautomer(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&tautomer),
            case["canonical_smiles"],
            "canonical tautomer mismatch for {smiles}"
        );
    }
}

#[test]
fn shared_neutralize_charges_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["neutralize_charges_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let neutral = chematic_chem::neutralize_charges(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&neutral),
            case["canonical_smiles"],
            "neutralization mismatch for {smiles}"
        );
    }
}

#[test]
fn shared_largest_fragment_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["largest_fragment_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let fragment = chematic_chem::largest_fragment(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&fragment),
            case["canonical_smiles"],
            "largest fragment mismatch for {smiles}"
        );
    }
}

fn assert_budgeted_parent_contract(
    document: &Value,
    section: &str,
    transform: fn(
        &chematic_core::Molecule,
        &chematic_chem::TautomerLimits,
    ) -> chematic_chem::ParentResult,
) {
    let contract = &document[section];
    assert_eq!(contract["schema_version"], 1);
    let limits_json = &contract["limits"];
    let mut limits = chematic_chem::TautomerLimits::default();
    limits.max_transforms = limits_json["max_transforms"].as_u64().unwrap() as usize;
    limits.max_tautomers = limits_json["max_tautomers"].as_u64().unwrap() as usize;
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let result = transform(&molecule, &limits);
        assert_eq!(
            chematic_smiles::canonical_smiles(&result.molecule),
            case["canonical_smiles"],
            "parent mismatch for {section}/{smiles}"
        );
        assert_eq!(format!("{:?}", result.status), case["status"]);
    }
}

#[test]
fn shared_budgeted_parent_contracts_match() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    assert_budgeted_parent_contract(
        &document,
        "tautomer_parent_contract",
        chematic_chem::tautomer_parent,
    );
    assert_budgeted_parent_contract(
        &document,
        "super_parent_contract",
        chematic_chem::super_parent,
    );
}

#[test]
fn shared_hydrogen_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["hydrogen_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let added = chematic_chem::add_hydrogens(&molecule);
        assert_eq!(
            chematic_smiles::canonical_smiles(&added),
            case["added_canonical_smiles"],
            "add hydrogens mismatch for {smiles}"
        );
        let removed = chematic_chem::remove_hydrogens(&added);
        assert_eq!(
            chematic_smiles::canonical_smiles(&removed),
            case["removed_canonical_smiles"],
            "remove hydrogens mismatch for {smiles}"
        );
    }
}

#[test]
fn shared_super_parent_report_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["super_parent_report_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let mut limits = chematic_chem::TautomerLimits::default();
        limits.max_transforms = contract["limits"]["max_transforms"].as_u64().unwrap() as usize;
        limits.max_tautomers = contract["limits"]["max_tautomers"].as_u64().unwrap() as usize;
        let result = chematic_chem::super_parent(&molecule, &limits);
        assert_eq!(
            chematic_smiles::canonical_smiles(&result.molecule),
            case["canonical_smiles"],
            "super-parent report result mismatch for {smiles}"
        );
        assert_eq!(format!("{:?}", result.status), case["status"]);
        match result.audit {
            chematic_chem::ParentAudit::Composed(stages) => {
                assert_eq!(
                    stages.len(),
                    contract["stage_names"].as_array().unwrap().len()
                );
            }
            other => panic!("expected composed parent audit, got {other:?}"),
        }
    }
}

#[test]
fn shared_resonance_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["resonance_contract"];
    assert_eq!(contract["schema_version"], 1);
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let flags = case["flags"].as_u64().unwrap();
        let options = chematic_chem::ResonanceOptions {
            allow_charge_separation: flags & 2 != 0,
            kekule_all: flags & 4 != 0,
            ..Default::default()
        };
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let result = chematic_chem::enumerate_resonance(&molecule, &options).unwrap();
        let status = match result.status() {
            chematic_chem::ResonanceStatus::Complete => "complete",
            chematic_chem::ResonanceStatus::StructureLimit => "structure_limit",
            chematic_chem::ResonanceStatus::StepLimit => "step_limit",
        };
        assert_eq!(status, case["status"], "status for {smiles}");
        let charges: Vec<Vec<i8>> = result
            .iter()
            .map(|m| m.atoms().map(|(_, a)| a.charge).collect())
            .collect();
        let bond_orders: Vec<Vec<u8>> = result
            .iter()
            .map(|m| {
                m.bonds()
                    .map(|(_, b)| match b.order {
                        chematic_core::BondOrder::Double => 2,
                        chematic_core::BondOrder::Triple => 3,
                        _ => 1,
                    })
                    .collect()
            })
            .collect();
        assert_eq!(
            serde_json::json!(charges),
            case["charges"],
            "charges for {smiles}"
        );
        assert_eq!(
            serde_json::json!(bond_orders),
            case["bond_orders"],
            "bond orders for {smiles}"
        );
    }
}

#[test]
fn shared_gasteiger_report_contract_matches() {
    let document: Value = serde_json::from_str(FIXTURE).expect("fixture JSON must parse");
    let contract = &document["gasteiger_report_contract"];
    assert_eq!(contract["schema_version"], 1);
    let tolerance = contract["tolerance"].as_f64().unwrap();
    for case in contract["cases"].as_array().unwrap() {
        let smiles = case["smiles"].as_str().unwrap();
        let mut options = chematic_chem::GasteigerOptions::default();
        if let Some(iterations) = case["options"]["iterations"].as_u64() {
            options.iterations = iterations as usize;
        }
        if let Some(initial) = case["options"]["initial_charges"].as_array() {
            options.initial_charges = Some(initial.iter().map(|v| v.as_f64().unwrap()).collect());
        }
        let molecule = chematic_smiles::parse(smiles).expect("fixture SMILES must parse");
        let result = chematic_chem::gasteiger_charges_with(&molecule, &options).unwrap();
        for (key, values) in [
            ("charges", &result.charges),
            ("hydrogen_charges", &result.hydrogen_charges),
        ] {
            let expected = case[key].as_array().unwrap();
            assert_eq!(values.len(), expected.len(), "{smiles} {key}");
            for (a, b) in values.iter().zip(expected) {
                assert!(
                    (a - b.as_f64().unwrap()).abs() < tolerance,
                    "{smiles} {key}"
                );
            }
        }
        let extrema = result.extrema().unwrap();
        for (key, value) in [
            ("max", extrema.max),
            ("min", extrema.min),
            ("max_abs", extrema.max_abs),
            ("min_abs", extrema.min_abs),
        ] {
            assert!(
                (value - case[key].as_f64().unwrap()).abs() < tolerance,
                "{smiles} {key}"
            );
        }
    }
}
