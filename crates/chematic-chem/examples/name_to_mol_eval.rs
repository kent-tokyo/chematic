//! Measure `name_to_mol` against a `name<TAB>SMILES` file (#2458).
//!
//! `cargo run --release -p chematic-chem --example name_to_mol_eval -- FILE SPLIT [LIMIT]`
//!
//! Names are split by a hash of the name: `dev` for development, `holdout`
//! for the one final measurement. Disagreements are printed to stdout as
//! `name<TAB>expected<TAB>read`, the counts to stderr.

use std::io::{BufRead, BufReader};

fn fnv1a(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, split, rest @ ..] = args.as_slice() else {
        return Err("usage: name_to_mol_eval FILE dev|holdout [LIMIT]".into());
    };
    let wanted = u64::from(split == "holdout");
    let limit: usize = rest.first().map_or(Ok(usize::MAX), |n| n.parse())?;
    let (mut names, mut read, mut matched) = (0usize, 0usize, 0usize);
    let (mut mismatched, mut unparsed) = (0usize, 0usize);
    for line in BufReader::new(std::fs::File::open(path)?).lines() {
        let line = line?;
        let Some((name, smiles)) = line.split_once('\t') else {
            continue;
        };
        // Synonyms are separated by `!`; take each name as its own case.
        for name in name.split('!') {
            if fnv1a(name) % 2 != wanted || names >= limit {
                continue;
            }
            names += 1;
            let Ok(molecule) = chematic_chem::name_to_mol(name) else {
                continue;
            };
            read += 1;
            let Ok(expected) = chematic_smiles::parse(smiles) else {
                unparsed += 1;
                continue;
            };
            // The reference SMILES are Kekulé; compare aromatic forms.
            let key = |m: &chematic_core::Molecule| {
                chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(m))
            };
            let got = key(&molecule);
            let expected = key(&expected);
            if got == expected {
                matched += 1;
            } else {
                mismatched += 1;
                println!("{name}\t{expected}\t{got}");
            }
        }
        if names >= limit {
            break;
        }
    }
    eprintln!(
        "names {names}, read {read}, matched {matched}, mismatched {mismatched}, \
         reference SMILES not parsed {unparsed}"
    );
    Ok(())
}
