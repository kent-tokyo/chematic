//! Refusals of the MOL2 `ar` bond kekulizer: rings with no Kekulé form.

use chematic_mol::{Mol2KekuleError, kekulize_mol2_record};

fn ring(elements: &[(&str, &str)]) -> String {
    let n = elements.len();
    let mut text =
        format!("@<TRIPOS>MOLECULE\nring\n{n} {n} 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n");
    for (i, (name, ty)) in elements.iter().enumerate() {
        let angle = i as f64 * std::f64::consts::TAU / n as f64;
        text.push_str(&format!(
            "{:>7} {name}{} {:>9.4} {:>9.4} {:>9.4} {ty} 1 RES 0.0000\n",
            i + 1,
            i + 1,
            1.4 * angle.cos(),
            1.4 * angle.sin(),
            0.0
        ));
    }
    text.push_str("@<TRIPOS>BOND\n");
    for i in 0..n {
        text.push_str(&format!(
            "{:>6} {:>4} {:>4} ar\n",
            i + 1,
            i + 1,
            (i + 1) % n + 1
        ));
    }
    text
}

#[test]
fn odd_carbon_ring_has_no_kekule_form() {
    let text = ring(&[("C", "C.ar"); 5]);
    match kekulize_mol2_record(&text) {
        Err(err @ Mol2KekuleError::Kekulization(_)) => assert!(!err.to_string().is_empty()),
        other => panic!("expected Kekulization, got {other:?}"),
    }
}
