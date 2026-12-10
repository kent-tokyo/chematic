//! Repeated analysis of one mmCIF structure: re-parse per call versus one
//! reusable parsed structure.
//!
//! `cargo run --release -p chematic-mol --example mmcif_selection_reuse -- <file.cif> [reparse|reuse] [repeats]`
//!
//! Prints wall time for `repeats` ligand contact queries and the process
//! peak resident set size (Linux `VmHWM`) so the two modes can be compared
//! in separate processes.
use std::time::Instant;

use chematic_mol::{
    MmcifAltLocFilter, MmcifMoleculeKind, MmcifSelectionQuery, parse_mmcif_macromolecule,
    parse_mmcif_structure,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("mmCIF path");
    let mode = args.get(2).map_or("reuse", String::as_str);
    let repeats: usize = args.get(3).and_then(|n| n.parse().ok()).unwrap_or(100);
    let text = std::fs::read_to_string(path).expect("readable mmCIF");
    let parsed = parse_mmcif_macromolecule(&text).expect("valid mmCIF");
    let ligands = parsed
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Ligand))
        .unwrap();
    let residues = parsed.selection_residues(&ligands).unwrap();
    let first = residues[0];
    let identity = &parsed.structure().document().residues[first].identity;
    let residue_query = MmcifSelectionQuery::new()
        .label_chain(identity.label_asym_id.clone().unwrap())
        .model(identity.model_num)
        .alt_loc(MmcifAltLocFilter::First);
    let document = parsed.structure().document();
    let first_alt = document.residues[first]
        .atom_indices
        .iter()
        .find_map(|&atom| document.atom_ids[atom].alt_id.as_deref());
    let start = Instant::now();
    let mut total = 0;
    for _ in 0..repeats {
        total += match mode {
            "reparse" => {
                let structure = parse_mmcif_structure(&text).unwrap();
                structure
                    .residue_contacts(first, first_alt, 4.0)
                    .unwrap()
                    .len()
            }
            _ => {
                // Select the same residue through the common query API.
                let query = parsed.select(&residue_query).unwrap();
                parsed.selection_contacts(&query, None, 4.0).unwrap().len()
            }
        };
    }
    let elapsed = start.elapsed();
    let peak = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmHWM"))
                .map(str::to_owned)
        })
        .unwrap_or_else(|| "VmHWM unavailable".to_owned());
    println!(
        "mode={mode} repeats={repeats} contacts_per_query={} total_ms={:.1} per_query_ms={:.3} {peak}",
        total / repeats.max(1),
        elapsed.as_secs_f64() * 1e3,
        elapsed.as_secs_f64() * 1e3 / repeats.max(1) as f64
    );
}
