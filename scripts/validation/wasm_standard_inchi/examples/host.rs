use std::io::BufRead;
fn main() {
    for line in std::io::stdin().lock().lines() {
        let s = line.unwrap();
        let r = match chematic_smiles::parse(&s) {
            Ok(m) => match chematic_inchi::standard_inchi(&m) {
                Ok(i) => { let k = chematic_inchi::standard_inchi_key(&i).unwrap_or_else(|e| format!("ERR {e}")); format!("{i}\t{k}") }
                Err(e) => format!("ERR {e}"),
            },
            Err(e) => format!("PARSE {e:?}"),
        };
        println!("{s}\t{r}");
    }
}
