//! Dump chematic's matches for the bond ring-count SMARTS `@{n}` and the
//! CXSMARTS joint-ring field `jr:` (RDKit extensions planned for the release
//! after 2026.09) over a SMILES corpus, one JSON row per molecule, for
//! `scripts/validation/rdkit_ring_query_extensions.py` to compare with an
//! emulation over RDKit 2026.09's ring information.
//!
//! ```text
//! cargo run -p chematic-smarts --release --example ring_query_extensions_dump -- \
//!     validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi > /tmp/dump.jsonl
//! ```

use chematic_core::Molecule;
use chematic_smarts::{CxRingQuery, MatchConfig, parse_cxsmarts_ring_query};
use std::io::{BufRead, Write};

/// Bond ring-count queries.
pub const BOND_QUERIES: &[&str] = &[
    "*@{0}*", "*@{1}*", "*@{2}*", "*@{3}*", "*@{2-}*", "*@{-1}*", "*@{1-2}*",
];

/// Joint-ring queries.
pub const JR_QUERIES: &[&str] = &[
    "*~*~* |jr:0,2|",
    "*~*~* |jr:0,-2|",
    "*~*~*~* |jr:0,1,3,-2|",
    "*~*(~*)~* |jr:0,2,jr:1,3|",
    "[!#1]~[!#1] |jr:0,-1|",
];

/// Sorted, uniquified target atom sets of `q` in `target`.
fn atom_sets(q: &CxRingQuery, target: &Molecule) -> Vec<Vec<u32>> {
    let mut sets: Vec<Vec<u32>> = q
        .find_matches(target, &MatchConfig::default())
        .into_iter()
        .map(|m| {
            let mut v: Vec<u32> = m.values().map(|a| a.0).collect();
            v.sort_unstable();
            v
        })
        .collect();
    sets.sort();
    sets
}

fn main() {
    let path = std::env::args().nth(1).expect("SMILES file");
    let file = std::io::BufReader::new(std::fs::File::open(path).expect("open"));
    let parse = |qs: &[&str]| -> Vec<CxRingQuery> {
        qs.iter()
            .map(|q| parse_cxsmarts_ring_query(q).unwrap())
            .collect()
    };
    let bond_queries = parse(BOND_QUERIES);
    let jr_queries = parse(JR_QUERIES);
    let out = std::io::stdout();
    let mut out = out.lock();
    for (row, line) in file.lines().enumerate() {
        let line = line.unwrap();
        let Some(smiles) = line.split_whitespace().next() else {
            continue;
        };
        let Ok(mol) = chematic_smiles::parse(smiles) else {
            continue;
        };
        let suppressed = chematic_smiles::rdkit_hydrogen_suppressed(&mol);
        let target = suppressed.as_ref().unwrap_or(&mol);
        let bond: Vec<_> = bond_queries.iter().map(|q| atom_sets(q, target)).collect();
        let jr: Vec<_> = jr_queries.iter().map(|q| atom_sets(q, target)).collect();
        writeln!(
            out,
            "{}",
            serde_json::json!({"row": row, "smiles": smiles, "bond": bond, "jr": jr})
        )
        .unwrap();
    }
}
