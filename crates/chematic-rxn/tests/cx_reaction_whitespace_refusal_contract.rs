use chematic_rxn::parse_reaction_cxsmiles;

#[test]
fn reaction_titles_are_refused() {
    let Err(error) = parse_reaction_cxsmiles("CC>>CC title") else {
        panic!("titles must be refused");
    };
    assert!(error.to_string().contains("whitespace"), "{error}");
}
