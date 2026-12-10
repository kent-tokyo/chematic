//! Dump BRICS/RECAP results for SMILES on stdin as JSON lines, for
//! `scripts/validation/brics_recap_rdkit_parity.py`.
use std::io::BufRead;

use chematic_rxn::fragmentation::{
    BricsDecomposeOptions, RecapOptions, break_brics_bonds, brics_decompose, find_brics_bonds,
    recap_decompose,
};

fn q(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            _ => o.push(c),
        }
    }
    o.push('"');
    o
}

fn list<I: IntoIterator<Item = String>>(it: I) -> String {
    format!(
        "[{}]",
        it.into_iter().map(|s| q(&s)).collect::<Vec<_>>().join(",")
    )
}

fn res(r: Result<Vec<String>, chematic_rxn::fragmentation::FragmentationError>) -> String {
    match r {
        Ok(v) => list(v),
        Err(e) => format!("{{\"error\":{}}}", q(&e.to_string())),
    }
}

fn main() {
    // `--bonds-only`: FindBRICSBonds and BreakBRICSBonds lanes only.
    let bonds_only = std::env::args().any(|a| a == "--bonds-only");
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let smi = line.split_whitespace().next().unwrap_or("").to_string();
        let Ok(mol) = chematic_smiles::parse(&smi) else {
            println!("{{\"smiles\":{},\"parse_error\":true}}", q(&smi));
            continue;
        };
        let def = BricsDecomposeOptions::default();
        let mut keep = BricsDecomposeOptions::default();
        keep.keep_non_leaf_nodes = true;
        let mut single = BricsDecomposeOptions::default();
        single.single_pass = true;
        let bonds = find_brics_bonds(&mol);
        let bonds_s = list(
            bonds
                .iter()
                .map(|b| format!("{},{},{},{}", b.atoms.0, b.atoms.1, b.labels.0, b.labels.1)),
        );
        let broken = res(break_brics_bonds(&mol, None).and_then(|m| {
            chematic_smiles::rdkit_canonical_smiles(&m)
                .map(|s| vec![s])
                .map_err(|e| chematic_rxn::fragmentation::FragmentationError::Smiles(e.to_string()))
        }));
        if bonds_only {
            println!(
                "{{\"smiles\":{},\"find_bonds\":{},\"break\":{}}}",
                q(&smi),
                bonds_s,
                broken
            );
            continue;
        }
        let recap = recap_decompose(&mol, &RecapOptions::default());
        let (leaves, all) = match &recap {
            Ok(h) => (
                list(h.leaves(0).into_keys()),
                list(h.all_children(0).into_keys()),
            ),
            Err(e) => {
                let s = format!("{{\"error\":{}}}", q(&e.to_string()));
                (s.clone(), s)
            }
        };
        println!(
            "{{\"smiles\":{},\"find_bonds\":{},\"break\":{},\"decompose\":{},\"keep_non_leaf\":{},\"single_pass\":{},\"recap_leaves\":{},\"recap_all\":{}}}",
            q(&smi),
            bonds_s,
            broken,
            res(brics_decompose(&mol, &def)),
            res(brics_decompose(&mol, &keep)),
            res(brics_decompose(&mol, &single)),
            leaves,
            all
        );
    }
}
