//! Read a MOL block into an `AnnotatedMolecule`, reverse its atom order and
//! write it as V2000 and V3000, so an external reader (RDKit) can check that
//! S-groups still name the same atoms. Used by
//! `scripts/validation/annotated_ctfile_rdkit_check.py`.
//!
//! `cargo run -p chematic-mol --example annotated_roundtrip_dump -- IN OUT_PREFIX`
//! writes `OUT_PREFIX.v2000.mol` and `OUT_PREFIX.v3000.mol`.

use chematic_core::AtomIdx;
use chematic_mol::MolFormat;
use chematic_mol::annotated_io::{read_annotated_mol, write_annotated_mol};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let [_, input, prefix] = &args[..] else {
        eprintln!("usage: annotated_roundtrip_dump IN OUT_PREFIX");
        std::process::exit(2);
    };
    let text = std::fs::read_to_string(input).expect("read input");
    let doc = read_annotated_mol(&text, 0).expect("parse input");
    let n = doc.molecule().atom_count() as u32;
    let order: Vec<AtomIdx> = (0..n).rev().map(AtomIdx).collect();
    let (moved, _) = doc.renumber_atoms(&order).expect("renumber");
    for (format, ext) in [(MolFormat::V2000, "v2000"), (MolFormat::V3000, "v3000")] {
        let written = write_annotated_mol(&moved, format).expect("write");
        if !written.omitted.is_empty() {
            eprintln!("{ext}: omitted {:?}", written.omitted);
        }
        std::fs::write(format!("{prefix}.{ext}.mol"), written.text).expect("write output");
    }
}
