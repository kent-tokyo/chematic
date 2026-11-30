//! Print chematic's sequence-built molecules for comparison with RDKit.
//!
//! Input (stdin): one `flavor<TAB>sequence` per line, flavor = RDKit number.
//! Output: one JSON object per line with SMILES and per-atom residue labels.
//! Used by `scripts/validation/fasta_sequence_rdkit.py`.

use std::io::{BufRead, Write};

use chematic_core::AtomIdx;
use chematic_mol::fasta::{ATOM_NAME_PROPERTY, RESIDUE_NAME_PROPERTY, RESIDUE_NUMBER_PROPERTY};
use chematic_mol::{SequenceFlavor, molecule_to_sequence, sequence_to_molecule};

fn main() {
    let stdin = std::io::stdin();
    let mut out = std::io::BufWriter::new(std::io::stdout());
    for line in stdin.lock().lines() {
        let line = line.expect("stdin");
        let (flavor, sequence) = line.split_once('\t').expect("flavor<TAB>sequence");
        let flavor = SequenceFlavor::from_rdkit_flavor(flavor.parse().expect("flavor number"))
            .expect("known flavor");
        let value = match sequence_to_molecule(sequence, flavor) {
            Ok(doc) => {
                let atoms: Vec<_> = (0..doc.molecule().atom_count())
                    .map(|i| {
                        let atom = AtomIdx(i as u32);
                        serde_json::json!([
                            doc.molecule().atom(atom).element.symbol(),
                            doc.atom_property(atom, ATOM_NAME_PROPERTY),
                            doc.atom_property(atom, RESIDUE_NAME_PROPERTY),
                            doc.atom_property(atom, RESIDUE_NUMBER_PROPERTY),
                        ])
                    })
                    .collect();
                serde_json::json!({
                    "smiles": chematic_smiles::write(doc.molecule()),
                    "atoms": atoms,
                    "sequence": molecule_to_sequence(&doc),
                })
            }
            Err(error) => serde_json::json!({ "error": error.to_string() }),
        };
        writeln!(out, "{value}").expect("stdout");
    }
}
