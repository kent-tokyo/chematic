//! Legacy and Chemilva paths name the same types: values cross without conversion.

fn takes_new(_: &chemilva_sds::Document) -> chemilva_sds::ValidationReport {
    chemilva_sds::validate_json("{}").map_or_else(
        |_| chemilva_sds::ValidationReport {
            consistent: false,
            issues: Vec::new(),
        },
        |_| unreachable!("{{}} is not a document"),
    )
}

#[test]
fn values_cross_between_legacy_and_chemilva_paths() {
    let old: chematic_sds::Document = chematic_sds::Document::from_json(include_str!(
        "../../chemilva-sds/tests/fixtures/synthetic-sds.json"
    ))
    .unwrap();
    let _: chemilva_sds::ValidationReport = takes_new(&old);
    let new: chemilva_sds::ValidationReport = old.validate();
    let _: chematic_sds::ValidationReport = new;
    let day: chemilva_core::Date = old.issued_on.clone();
    let _: chematic_regulatory::Date = day;
    let mixture: chemilva_regulatory::mixture::Mixture = old.mixture_input().unwrap();
    let _: chematic_regulatory::mixture::Mixture = mixture;
    let law: chematic_regulatory::registry::Law = chemilva_regulatory::registry::Law::JpPrtr;
    let identifier: chematic_ghs::Identifier =
        chemilva_regulatory::Identifier::Cas("71-43-2".into());
    let _ = (law, identifier);
}
