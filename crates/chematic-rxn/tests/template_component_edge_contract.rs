//! Contracts for SMIRKS template edge spellings: grouped product components,
//! two-letter aromatic and extended-chirality product atoms, and unclosed
//! component groups.

use chematic_rxn::{PreparedReaction, TransformError, run_reactants};

fn mol(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

#[test]
fn grouped_product_component_that_is_not_smiles_is_rejected() {
    let err = match PreparedReaction::new("[C:1][O:2]>>([C:1]1.[O:2])") {
        Ok(_) => panic!("unclosed ring in a grouped product must be refused"),
        Err(err) => err,
    };
    assert!(matches!(err, TransformError::SmirksParse(_)), "{err:?}");
}

#[test]
fn grouped_product_components_stay_one_molecule() {
    let products = run_reactants("[C:1][O:2]>>([C:1].[O:2])", &[&mol("CO")]).unwrap();
    assert_eq!(products.len(), 1);
    assert_eq!(products[0].len(), 1);
    assert_eq!(products[0][0].atom_count(), 2);
}

#[test]
fn unclosed_reactant_group_is_rejected() {
    assert!(PreparedReaction::new("([C:1].[O:2]>>[C:1][O:2]").is_err());
}

#[test]
fn two_letter_aromatic_and_extended_chirality_product_atoms_parse() {
    for smirks in [
        "[c:1]1[c:2][c:3][c:4][s:5]1>>[c:1]1[c:2][c:3][c:4][se:5]1",
        "[C:1]>>[C@TH1:1]",
        "[C:1]>>[C@SP1:1]",
        "[C:1]>>[13C@@H:1]",
    ] {
        PreparedReaction::new(smirks).unwrap_or_else(|e| panic!("{smirks}: {e}"));
    }
}

#[test]
fn rdkit_conventions_ignore_aromatic_bond_colons() {
    use chematic_rxn::query::rdkit_compat::validate_rdkit_conventions;
    assert_eq!(validate_rdkit_conventions("c:c>>c:c"), Ok(()));
    assert!(validate_rdkit_conventions("CC").is_err());
}

#[test]
fn reaction_smarts_component_parse_error_names_the_component() {
    let err = chematic_rxn::query::parse_reaction_smarts("[C:1](>>[C:1]").unwrap_err();
    assert!(
        matches!(
            &err,
            chematic_rxn::ReactionQueryError::SmartsParseError { smarts, .. } if smarts == "[C:1]("
        ),
        "{err:?}"
    );
}

#[test]
fn reaction_smarts_maps_cover_agents_and_three_part_form() {
    let pattern = chematic_rxn::query::parse_reaction_smarts("[C:1]>[O:2]>[C:1]").unwrap();
    let info = &pattern.map_number_info;
    assert!(info.reactant_maps.contains(&1) && info.product_maps.contains(&1));
    assert!(info.agent_maps.contains(&2) && info.all_map_numbers.contains(&2));
    let single = chematic_rxn::query::parse_reaction_smarts("[C:1]>[C:1]").unwrap();
    assert!(single.map_number_info.agent_maps.is_empty());
    let err = chematic_rxn::query::parse_reaction_smarts("[C:1]>>[C:2]").unwrap_err();
    assert!(
        matches!(
            err,
            chematic_rxn::ReactionQueryError::MapNumberMismatch { map_num: 1, .. }
        ),
        "{err:?}"
    );
}

#[test]
fn library_batch_query_over_no_reactions_reports_zero_percent() {
    let mut library = chematic_rxn::ReactionPatternLibrary::new();
    library
        .add_pattern_from_smarts("ester".to_string(), "[C:1]>>[C:1]")
        .unwrap();
    let results = chematic_rxn::batch_query_with_library(&[], &library);
    let ester = &results["ester"];
    assert_eq!(ester.total_reactions, 0);
    assert_eq!(ester.match_percentage, 0.0);
}

#[test]
fn ring_bond_between_two_product_groups_is_rejected() {
    // The products parse as one SMILES ("[C:1]1.[O:2]1"), but each group on
    // its own leaves a ring bond unclosed.
    let err = match PreparedReaction::new("[C:1][O:2]>>([C:1]1).([O:2]1)") {
        Ok(_) => panic!("a ring bond across product groups must be refused"),
        Err(err) => err,
    };
    assert!(matches!(err, TransformError::SmirksParse(_)), "{err:?}");
}
