use std::time::{Duration, Instant};
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let contents = std::fs::read_to_string(path).unwrap();
    let lines: Vec<_> = contents
        .lines()
        .filter(|s| chematic_smiles::parse(s).is_ok())
        .collect();
    let operation = std::env::args()
        .nth(3)
        .unwrap_or_else(|| "estate".to_owned());
    let repetitions = std::env::args()
        .nth(2)
        .and_then(|n| n.parse().ok())
        .unwrap_or(10);
    let mut elapsed = Duration::ZERO;
    let mut checksum = 0.0;
    for _ in 0..repetitions {
        let molecules: Vec<_> = lines
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let start = Instant::now();
        for mol in &molecules {
            let values = if operation == "parity" {
                vec![chematic_perception::rdkit_parity_view_is_identity(mol) as u8 as f64]
            } else if operation == "usrcat" {
                chematic_chem::usrcat(mol).to_vec()
            } else if operation == "vsa" {
                chematic_chem::estate_vsa(mol)
            } else {
                chematic_chem::estate_indices(mol)
            };
            for x in values {
                checksum += std::hint::black_box(x);
            }
        }
        elapsed += start.elapsed();
    }
    println!("{} {}", elapsed.as_secs_f64(), checksum);
}
