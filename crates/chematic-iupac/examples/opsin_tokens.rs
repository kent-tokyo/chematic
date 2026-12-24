//! Print the OPSIN tokenisations of each line of stdin, for comparison with
//! the Java implementation.

use chematic_iupac::opsin::{lexicon::lexicon, tokenise::parses};
use std::io::BufRead;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for line in std::io::stdin().lock().lines() {
        let word = line?;
        let lower = word.to_ascii_lowercase();
        match parses(&word, &lower) {
            Err(_) => println!("ERR"),
            Ok(result) => {
                let text: Vec<String> = result
                    .parses
                    .iter()
                    .map(|p| {
                        let parts: Vec<String> = p
                            .symbols
                            .iter()
                            .zip(&p.tokens)
                            .map(|(&s, t)| {
                                format!("{}:{t}", lexicon().symbols[usize::from(s)].code)
                            })
                            .collect();
                        parts.join(" ")
                    })
                    .collect();
                println!("{}\t{}", result.parsed, text.join("\t"));
            }
        }
    }
    Ok(())
}
