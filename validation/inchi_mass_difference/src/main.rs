// Read the one-atom records emitted by check.py, in input order.
use chematic_core::AtomIdx;
use chematic_mol::parse_mol;
use std::io::{self, Read};

fn main() -> io::Result<()> {
    let mut sdf = String::new();
    io::stdin().read_to_string(&mut sdf)?;
    for (index, block) in sdf.split_terminator("$$$$\n").enumerate() {
        let (mol, _) = parse_mol(block).unwrap_or_else(|e| panic!("record {}: {e:?}", index + 1));
        println!("{}", mol.atom(AtomIdx(0)).isotope.unwrap_or(0));
    }
    Ok(())
}
