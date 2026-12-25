//! The OPSIN port reads a fixed set of names as it did when they were chosen,
//! which was as OPSIN reads them for the SureChEMBL and PubChem development
//! names. A change that is meant has to update the file.

use chematic_iupac::opsin;
use chematic_smiles::canonical_smiles;

#[test]
fn fixed_names_read_as_recorded() {
    let mut wrong = Vec::new();
    let rows = include_str!("data/opsin_readings.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'));
    for row in rows {
        let mut columns = row.split('\t');
        let (Some(mode), Some(name), Some(expected)) =
            (columns.next(), columns.next(), columns.next())
        else {
            panic!("bad row: {row}");
        };
        let result = if mode == "lenient" {
            opsin::read_lenient(name)
        } else {
            opsin::read(name)
        };
        let found = match result {
            Ok(r) => format!("OK {} {}", r.warnings.len(), canonical_smiles(&r.molecule)),
            Err(_) => "ERR".to_string(),
        };
        if found != expected {
            wrong.push(format!("{name}: {found}, not {expected}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn names_over_the_length_limit_are_refused() {
    let name = format!("{}methane", "oxy".repeat(20_000));
    assert!(opsin::read(&name).is_err());
    assert!(opsin::read_lenient(&name).is_err());
}
