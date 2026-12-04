//! Read BigSMILES lines from stdin and print each as a V3000 MOL block with
//! its SRU S-group, followed by `$$$$` (an SD file), for checking the
//! S-group with another toolkit.
use std::io::BufRead;

fn main() {
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let doc = chematic_mol::read_bigsmiles(line.trim()).expect("BigSMILES");
        let written =
            chematic_mol::annotated_io::write_annotated_mol(&doc, chematic_mol::MolFormat::V3000)
                .expect("MOL block");
        print!("{}", written.text);
        println!("> <bigsmiles>\n{}\n\n$$$$", line.trim());
    }
}
