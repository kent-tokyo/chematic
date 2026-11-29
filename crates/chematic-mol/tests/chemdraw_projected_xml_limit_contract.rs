//! ChemDraw input projected to CDXML is checked against the output budget
//! before the CDXML reader runs.
use chematic_mol::{
    CdxmlError, ChemDrawError, ChemDrawFormat, ChemDrawLimits, ChemDrawOptions,
    parse_chemdraw_block_with_limits,
};

#[test]
fn projected_cdxml_over_the_output_budget_is_refused() {
    let input = b"<?xml version=\"1.0\"?><CDXML><page/></CDXML>";
    let limits = ChemDrawLimits {
        max_output_bytes: 16,
        ..ChemDrawLimits::default()
    };
    let Err(err) = parse_chemdraw_block_with_limits(
        input,
        ChemDrawFormat::Cdxml,
        &ChemDrawOptions::default(),
        &limits,
    ) else {
        panic!("projected XML over the output budget must be refused");
    };
    assert!(matches!(
        err,
        ChemDrawError::Limit {
            resource: "projected XML bytes",
            limit: 16
        }
    ));
    assert!(err.to_string().contains("projected XML bytes"));
}

#[test]
fn cdxml_atom_limit_error_names_the_limit() {
    assert_eq!(
        CdxmlError::TooManyAtoms(5).to_string(),
        "CDXML document exceeds atom limit (5)"
    );
}
