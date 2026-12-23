//! Refusals of malformed XSF datagrid blocks, RXN V3000 bodies and CJSON bond
//! indices, and the text of a space-group conflict.

use chematic_mol::{
    NucleicAcidLimits, parse_cjson, parse_rxn_v3000,
    space_group::{SpaceGroupError, hall_symbol_operations},
    validate_nucleic_acid_json,
    xsf::parse_xsf,
    xsf_grid::{XsfGridError, XsfGridLimits, extract_xsf_grids},
};

fn refusal(edit: impl Fn(&mut Vec<String>)) -> String {
    let mut record = parse_xsf(include_str!("fixtures/xsf_grid/ase.xsf")).unwrap();
    let block = record
        .blocks
        .iter_mut()
        .find(|b| b[0].trim().eq_ignore_ascii_case("BEGIN_BLOCK_DATAGRID_3D"))
        .unwrap();
    edit(block);
    let limits = XsfGridLimits {
        max_grids: 3,
        max_points_per_grid: 100,
        max_total_points: 100,
    };
    match extract_xsf_grids(&record, limits) {
        Err(XsfGridError::Invalid(what)) => what.into(),
        other => panic!("expected a refusal, got {other:?}"),
    }
}

fn line_of(block: &[String], prefix: &str) -> usize {
    block
        .iter()
        .position(|l| l.trim().to_ascii_uppercase().starts_with(prefix))
        .unwrap()
}

#[test]
fn malformed_datagrid_blocks_name_what_is_wrong() {
    let header = |block: &[String]| line_of(block, "BEGIN_DATAGRID_3D");
    assert_eq!(refusal(|b| b.truncate(b.len() - 1)), "block");
    assert_eq!(
        refusal(|b| {
            let at = header(b);
            b[at] = "BEGIN_DATAGRID_3D two words".into();
        }),
        "grid label"
    );
    assert_eq!(
        refusal(|b| {
            let at = header(b);
            b[at + 1] = "2 3".into();
        }),
        "dimensions"
    );
    assert_eq!(
        refusal(|b| {
            let at = header(b);
            b[at + 2] = "1 2".into();
        }),
        "vector"
    );
    assert_eq!(
        refusal(|b| {
            let at = header(b);
            b[at + 2] = "1 2 3 4".into();
        }),
        "vector"
    );
    assert_eq!(
        refusal(|b| {
            let at = header(b);
            let end = b.len() - 1;
            b.drain(at..end);
        }),
        "empty block"
    );
}

#[test]
fn rxn_v3000_refuses_a_broken_body() {
    let head = "$RXN V3000\n\n\n\n";
    for body in [
        "M  V30 COUNT 1 1\nM  END\n",
        "M  V30 COUNTS 0 0\nM  END\nM  V30 BEGIN REACTANT\n",
        "M  V30 COUNTS 0 0\nnot a V30 line\nM  END\n",
        "M  V30 COUNTS 0 0\nM  V30 END REACTANT\nM  END\n",
    ] {
        assert!(parse_rxn_v3000(&format!("{head}{body}")).is_err(), "{body}");
    }
    assert!(parse_rxn_v3000(&format!("{head}M  V30 COUNTS 0 0\nM  END\n\n")).is_ok());
}

#[test]
fn cjson_bond_index_past_the_atoms_is_refused() {
    let json = r#"{"chemicalJson":1,"atoms":{"elements":{"number":[6,6]}},
        "bonds":{"connections":{"index":[0,7]},"order":[1]}}"#;
    let Err(error) = parse_cjson(json) else {
        panic!("bond index 7 of 2 atoms was accepted");
    };
    let error = error.to_string();
    assert!(error.contains('7'), "{error}");
}

#[test]
fn space_group_conflict_names_both_groups() {
    let error = SpaceGroupError::Conflicting {
        first: "P 1".into(),
        second: "P -1".into(),
    };
    assert_eq!(error.to_string(), "space group 'P 1' disagrees with 'P -1'");
}

#[test]
fn hall_symbols_that_are_not_space_groups_are_refused() {
    for symbol in ["P 2 2 2 2 2", "P 4 4*"] {
        assert!(hall_symbol_operations(symbol).is_err(), "{symbol}");
    }
}

#[test]
fn a_linear_strand_with_an_extra_linkage_is_refused() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/nucleic_acid_document_contract.json"
    )))
    .unwrap();
    let mut document = fixture["valid_cases"][0]["document"].clone();
    let linkages = document["linkages"].as_array_mut().unwrap();
    let extra = linkages[0].clone();
    linkages.push(extra);
    let envelope = validate_nucleic_acid_json(&document.to_string(), &NucleicAcidLimits::default());
    assert_eq!(envelope["ok"], false, "{envelope}");
}
