//! Accuracy on classification cases published by Japan Customs
//! (輸入貨物の品目分類事例, all chapter 29 and 38 cases listed on 2026-12-28).
//! The inputs were typed by hand from each case's description of the goods.
//! The cases were read only after the rules were written; do not tune the rules
//! or the substance list to them.
#![cfg(feature = "structure")]
use chemilva_hs::{Direction, Estimator, Product, Status, Table};

#[derive(serde::Deserialize)]
struct Case {
    url: String,
    expected: String,
    product: serde_json::Value,
}

#[test]
fn published_cases() {
    let estimator = Estimator::new(Table::japan(Direction::Import).unwrap()).unwrap();
    let cases: Vec<Case> = serde_json::from_str(include_str!("data/customs-cases.json")).unwrap();
    // Correct at chapter, heading and subheading, by the first candidate.
    let mut correct = [0usize; 3];
    let mut answered = 0;
    let mut wrong = Vec::new();
    for case in &cases {
        let mut product = case.product.clone();
        product["direction"] = "import".into();
        product["as_of"] = "2026-12-28".into();
        let product: Product = serde_json::from_value(product).unwrap();
        let result = estimator.suggest(&product).unwrap();
        assert!(result.candidates.iter().all(|c| !c.evidence.is_empty()));
        let Some(first) = result.candidates.first() else {
            println!("{}: {:?}, no candidate", case.url, result.status);
            continue;
        };
        answered += 1;
        let code = first.code.as_str();
        for (n, digits) in [2, 4, 6].into_iter().enumerate() {
            if code.len() >= digits && code[..digits] == case.expected[..digits] {
                correct[n] += 1;
            }
        }
        println!(
            "{}: {:?} {code}, expected {}",
            case.url, result.status, case.expected
        );
        if result.status == Status::SingleCandidate && !case.expected.starts_with(code) {
            wrong.push(&case.url);
        }
    }
    println!(
        "cases {}, answered {answered}, chapter {} heading {} subheading {}",
        cases.len(),
        correct[0],
        correct[1],
        correct[2]
    );
    // Holding back is acceptable; naming a wrong single candidate is not.
    assert!(wrong.is_empty(), "{wrong:?}");
}
