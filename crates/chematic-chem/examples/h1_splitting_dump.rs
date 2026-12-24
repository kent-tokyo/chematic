//! One SMILES per input line, one line of predicted 1H signals per output
//! line (`shift:hydrogens:multiplicity:kinds`, `;`-separated), empty when the
//! molecule cannot be predicted in full. Used by
//! `scripts/validation/check_h1_splitting.py`.

use std::io::BufRead;
fn main() {
    for line in std::io::stdin().lock().lines() {
        let s = line.unwrap();
        let out = chematic_smiles::parse(&s).ok().and_then(|m| {
            let r = chematic_chem::predict_h1_splitting(&m).ok()?;
            if !r.unsupported.is_empty() {
                return None;
            }
            let v: Vec<String> = r
                .signals
                .iter()
                .map(|x| {
                    format!(
                        "{:.3}:{}:{}:{}",
                        x.shift,
                        x.hydrogens,
                        x.multiplicity,
                        x.couplings
                            .iter()
                            .map(|c| c.kind.code())
                            .collect::<Vec<_>>()
                            .join("+")
                    )
                })
                .collect();
            Some(v.join(";"))
        });
        println!("{}", out.unwrap_or_default());
    }
}
