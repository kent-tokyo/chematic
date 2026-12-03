//! Read each InChI of a file (one per line) with the pure-Rust reader, write
//! it back with the IUPAC library, and list the InChIs that change.
//!
//! `cargo run --release -p chematic-inchi --features native-inchi --example inchi_roundtrip_scan -- FILE`

use std::io::BufRead;
fn main() {
    let path = std::env::args().nth(1).expect("FILE");
    let (mut ok, mut bad) = (0, 0);
    for line in std::io::BufReader::new(std::fs::File::open(path).unwrap()).lines() {
        let inchi = line.unwrap();
        let back = chematic_inchi::parse_inchi(&inchi)
            .map_err(|e| e.to_string())
            .and_then(|m| chematic_inchi::standard_inchi(&m).map_err(|e| e.to_string()));
        if back.as_deref() == Ok(inchi.as_str()) {
            ok += 1
        } else {
            bad += 1;
            println!(
                "FAIL {inchi}\n  {back:?}\n  {:?}",
                chematic_inchi::parse_inchi(&inchi).map(|m| chematic_smiles::write(&m))
            );
        }
    }
    println!("ok {ok} bad {bad}");
}
