//! A type reached through `chemilva` is the child crate's type.

#[test]
#[cfg(feature = "regulatory")]
fn regulatory_types_are_the_same() {
    let id: chemilva_regulatory::Identifier =
        chemilva::regulatory::Identifier::Cas("71-43-2".into());
    let _: chemilva::core::Identifier = id;
}

#[test]
#[cfg(feature = "sds")]
fn sds_outcomes_are_the_same() {
    let outcome: chemilva_sds::Outcome = chemilva::sds::Outcome::Failed;
    let _: chemilva::sds::Outcome = outcome;
}

#[test]
#[cfg(feature = "ghs")]
fn ghs_types_are_the_same() {
    let same = |c: chemilva_ghs::Catalog| -> chemilva::ghs::Catalog { c };
    let _ = same;
}
