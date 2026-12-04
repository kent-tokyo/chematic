//! Judge every template of a SMIRKS file against every molecule of a SMILES
//! file with `ReactionTemplateSet`, printing one `molecule template slot`
//! line per matching reactant slot (molecule-major, ascending).
//!
//! ```text
//! cargo run --release -p chematic-rxn --example template_set_corpus -- \
//!     templates.smirks molecules.smi [native|rdkit] > slots.txt
//! ```
//!
//! Timing and counts go to stderr. Templates that do not compile are
//! counted on stderr and replaced by an inert template so indices stay
//! aligned with the input file.
use std::io::Write;
use std::time::Instant;

use chematic_rxn::{ReactionTemplateSet, TemplateProfile};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let templates = std::fs::read_to_string(&args[1]).expect("templates file");
    let smiles = std::fs::read_to_string(&args[2]).expect("smiles file");
    let profile = match args.get(3).map(String::as_str) {
        Some("rdkit") => TemplateProfile::Rdkit,
        _ => TemplateProfile::Native,
    };
    let t0 = Instant::now();
    let mut refused = 0usize;
    let lines: Vec<String> = templates
        .lines()
        .enumerate()
        .map(|(i, line)| {
            // Compile one at a time so a refused template is replaced by an
            // inert one and indices stay aligned with the input file.
            match ReactionTemplateSet::from_smirks([line], profile) {
                Ok(_) => line.to_string(),
                Err(e) => {
                    refused += 1;
                    if refused <= 5 {
                        eprintln!("template {i} does not compile: {}", e.error);
                    }
                    "[Xe:1]>>[Xe:1]".to_string()
                }
            }
        })
        .collect();
    eprintln!("{refused} templates refused");
    let set = ReactionTemplateSet::from_smirks(&lines, profile).expect("filtered templates");
    eprintln!("compiled {} templates in {:.2?}", set.len(), t0.elapsed());
    let mols: Vec<_> = smiles
        .lines()
        .map(|s| chematic_smiles::parse(s.split_whitespace().next().unwrap_or("")).ok())
        .collect();
    let t1 = Instant::now();
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let mut pairs = 0usize;
    for (m, mol) in mols.iter().enumerate() {
        let Some(mol) = mol else { continue };
        for s in set.reactant_slots(mol) {
            pairs += 1;
            writeln!(out, "{m} {} {}", s.template, s.slot).unwrap();
        }
    }
    eprintln!(
        "{} molecules x {} templates: {pairs} matching slots in {:.2?}",
        mols.len(),
        set.len(),
        t1.elapsed()
    );
    let pool: Vec<_> = mols.iter().flatten().collect();
    let t2 = Instant::now();
    let runnable = set.applicable_to_pool(&pool);
    eprintln!(
        "{} templates runnable on the {}-molecule pool ({} multi-reactant) in {:.2?}",
        runnable.len(),
        pool.len(),
        runnable.iter().filter(|a| a.candidates.len() > 1).count(),
        t2.elapsed()
    );
}
