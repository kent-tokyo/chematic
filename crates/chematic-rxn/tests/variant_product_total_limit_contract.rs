use chematic_rxn::{ReactionTransformLimits, TransformError, run_reactants_with_limits};

#[test]
fn products_summed_across_primitive_variants_respect_the_match_limit() {
    let reactant = chematic_smiles::parse("Nc1ccccn1").unwrap();
    let limits = ReactionTransformLimits {
        max_matches: 1,
        ..Default::default()
    };
    let result = run_reactants_with_limits("[#7:1]>>[#7:1]", &[&reactant], &limits);
    assert!(
        matches!(
            result,
            Err(TransformError::ResourceLimit {
                resource: "reaction products",
                ..
            })
        ),
        "{:?}",
        result.map(|p| p.len())
    );
}
