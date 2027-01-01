//! Collision report for the molecules of a SMILES file.
//!
//! `cargo run --release -p chematic-fp --example fingerprint_quality -- molecules.smi [radius]`
//!
//! Each line starts with a SMILES; the rest of the line is ignored.

use std::error::Error;

use chematic_fp::{CollisionStats, fingerprint_quality};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: fingerprint_quality FILE [radius]")?;
    let radius = args.next().map_or(Ok(2), |r| r.parse())?;

    let text = std::fs::read_to_string(path)?;
    let mut molecules = Vec::new();
    let mut unreadable = 0usize;
    for smiles in text.lines().filter_map(|l| l.split_whitespace().next()) {
        match chematic_smiles::parse(smiles) {
            Ok(mol) => molecules.push(mol),
            Err(_) => unreadable += 1,
        }
    }

    let report = fingerprint_quality(&molecules, radius, &[512, 1024, 2048, 4096, 8192, 16384]);
    println!(
        "molecules {} (duplicates {}, unreadable {unreadable}), radius {radius}",
        report.molecules, report.duplicates
    );
    let row = |name: String, stats: CollisionStats| {
        println!(
            "{name:<16} distinct {:>8}  colliding {:>8}  from folding {:.4}%",
            stats.distinct_fingerprints,
            stats.colliding_molecules,
            100.0 * report.folding_collision_rate(stats)
        );
    };
    row("unfolded counts".into(), report.unfolded_counts);
    row("unfolded bits".into(), report.unfolded_bits);
    for &(nbits, stats) in &report.folded {
        row(format!("{nbits} bits"), stats);
    }
    println!(
        "stereoisomers {} (separated by chiral ECFP: {})",
        report.stereoisomers, report.stereoisomers_separated_by_chirality
    );
    match report.recommended_nbits(0.001) {
        Some(nbits) => println!("smallest width with <= 0.1% folding collisions: {nbits}"),
        None => println!("no measured width has <= 0.1% folding collisions"),
    }
    Ok(())
}
