//! Local single-threaded top-1 timing over line-separated SMILES inputs.
use chematic_fp::{FpType, PreparedFingerprintIndex, rdkit_morgan_ecfp4_bitvec};
use std::io::{BufRead, BufReader};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let database = args.next().ok_or("missing database path")?;
    let queries = args.next().ok_or("missing query path")?;
    let mut index = PreparedFingerprintIndex::new(&[], FpType::RdkitEcfp4);
    index.reserve(1_000_000);
    for line in BufReader::new(std::fs::File::open(database)?).lines() {
        let mol = chematic_smiles::parse(&line?)?;
        index.try_push(&mol)?;
    }
    let index = index.into_population_sorted();
    eprintln!("rows={}", index.len());
    for (number, line) in BufReader::new(std::fs::File::open(queries)?)
        .lines()
        .enumerate()
    {
        let mol = chematic_smiles::parse(&line?)?;
        let fp = rdkit_morgan_ecfp4_bitvec(&mol)?;
        let expected = index.search_fp_threshold(&fp, 0.3, 1);
        for repetition in 0..10 {
            let start = Instant::now();
            let actual = index.search_fp_threshold(std::hint::black_box(&fp), 0.3, 1);
            let ns = start.elapsed().as_nanos();
            assert_eq!(actual, expected);
            match actual.first() {
                Some((id, score)) => {
                    println!("{number},{repetition},{id},{},{ns}", score.to_bits())
                }
                None => println!("{number},{repetition},none,none,{ns}"),
            }
        }
    }
    Ok(())
}
