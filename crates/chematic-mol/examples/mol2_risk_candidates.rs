//! Emit MOL2 source-graph risk reports for tab-separated index/SMILES rows.
use std::io::{self, BufRead};

use chematic_mol::{HubOptions, hub_convert_to_mol2_with_report};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let options = HubOptions::default();
    for line in io::stdin().lock().lines() {
        let line = line?;
        let (index, smiles) = line.split_once('\t').ok_or("expected index<TAB>SMILES")?;
        let index: usize = index.parse()?;
        let output = hub_convert_to_mol2_with_report(smiles, "smi", &options)?;
        if output.structures.len() != 1 {
            return Err("expected exactly one source structure".into());
        }
        println!(
            "{}",
            serde_json::json!({"index": index, "report": output.structures[0]})
        );
    }
    Ok(())
}
