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

#[test]
fn nitrido_replacement_preserves_the_remaining_attachment_sites() {
    for (name, smiles) in [
        // IUPAC Blue Book P-68.3.2.3.2.2: the methoxy and aryl groups both attach to P.
        (
            "4-(methoxyphosphoronitridoyl)benzene-1-sulfonic acid",
            "COP(#N)C1=CC=C(C=C1)S(=O)(=O)O",
        ),
        ("phenylphosphononitridic acid", "N#P(O)C1=CC=CC=C1"),
        ("nitridophosphoric acid", "N#P(O)O"),
        // Generated probes for charge conversion and a non-phosphorus center.
        ("phenylphosphononitridoylium", "N#[P+]C1=CC=CC=C1"),
        ("arsoronitridoyl dichloride", "N#[As](Cl)Cl"),
    ] {
        let expected = canonical_smiles(&chematic_smiles::parse(smiles).unwrap());
        for read in [opsin::read, opsin::read_lenient] {
            let result = read(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(canonical_smiles(&result.molecule), expected, "{name}");
        }
    }
    for read in [opsin::read, opsin::read_lenient] {
        assert!(read("phenylphosphononitridoyl dichloride").is_err());
    }
}

#[test]
fn glycidates_number_the_carboxyl_carbon_first() {
    for (name, smiles) in [
        ("ethyl glycidate", "CCOC(=O)C1CO1"),
        ("ethyl 2-phenylglycidate", "CCOC(=O)C1(C2=CC=CC=C2)CO1"),
        ("ethyl 3-phenylglycidate", "CCOC(=O)C1C(C2=CC=CC=C2)O1"),
        (
            "ethyl 3-methyl-3-phenylglycidate",
            "CCOC(=O)C1C(C)(C2=CC=CC=C2)O1",
        ),
    ] {
        let expected = canonical_smiles(&chematic_smiles::parse(smiles).unwrap());
        for read in [opsin::read, opsin::read_lenient] {
            let result = read(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(canonical_smiles(&result.molecule), expected, "{name}");
        }
    }
}
