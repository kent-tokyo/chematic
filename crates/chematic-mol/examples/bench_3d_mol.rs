use std::time::Instant;
fn main() {
    let path = std::env::args().nth(1).expect("SDF input");
    let input = std::fs::read_to_string(path).unwrap();
    let mut samples = Vec::new();
    for record in input.split("$$$$").filter(|r| !r.trim().is_empty()) {
        let block = record.trim_start_matches(['\r', '\n']);
        let end = block.find("M  END").unwrap() + "M  END".len();
        let started = Instant::now();
        let (mol, _) = chematic_mol::parse_mol(&block[..end]).unwrap();
        let smiles = chematic_smiles::canonical_smiles(&mol);
        samples.push(started.elapsed().as_secs_f64() * 1000.0);
        println!("{smiles}");
    }
    samples.sort_by(f64::total_cmp);
    let n = samples.len();
    let sum: f64 = samples.iter().sum();
    eprintln!(
        "count={n} median_ms={} p95_ms={} total_ms={sum}",
        (samples[(n - 1) / 2] + samples[n / 2]) / 2.0,
        samples[(95 * n).div_ceil(100) - 1]
    );
}
