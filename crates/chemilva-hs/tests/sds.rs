#![cfg(feature = "sds")]
use chemilva_hs::{Composition, Direction, Product};
use chemilva_sds::{Basis, Component, Concentration, Document};

fn document(complete: bool, parts: &[(&str, f64)]) -> Document {
    let mut d = Document::from_json(include_str!(
        "../../chemilva-sds/tests/fixtures/synthetic-sds.json"
    ))
    .unwrap();
    d.product.cas = None;
    d.composition.complete = complete;
    d.composition.components = parts
        .iter()
        .enumerate()
        .map(|(i, &(cas, percent))| Component {
            id: i.to_string(),
            name: format!("part {i}"),
            cas: Some(cas.into()),
            identity_note: String::new(),
            concentration: Concentration {
                min: percent,
                max: percent,
                basis: Basis::MassPercent,
            },
            references: Vec::new(),
        })
        .collect();
    d
}

fn convert(complete: bool, parts: &[(&str, f64)]) -> Product {
    Product::from_sds(
        &document(complete, parts),
        Direction::Import,
        "2026-12-28".parse().unwrap(),
    )
}

#[test]
fn only_what_the_sds_says() {
    let pure = convert(true, &[("67-64-1", 99.5)]);
    assert_eq!(pure.composition, Some(Composition::Substance));
    assert_eq!(pure.cas.as_deref(), Some("67-64-1"));
    let wet = convert(true, &[("7732-18-5", 50.0), ("1310-73-2", 50.0)]);
    assert_eq!(wet.composition, Some(Composition::AqueousSolution));
    assert_eq!(wet.cas.as_deref(), Some("1310-73-2"));
    for unknown in [
        convert(false, &[("67-64-1", 100.0)]),
        convert(true, &[("67-64-1", 60.0)]),
        convert(true, &[("67-64-1", 50.0), ("67-56-1", 50.0)]),
    ] {
        assert_eq!(unknown.composition, None);
        assert_eq!(unknown.cas, None);
    }
}
