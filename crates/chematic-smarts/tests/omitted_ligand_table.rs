//! Runs every case of `validation/stereo_omitted_ligand`: where the fourth
//! ligand of `@` stands when only three are written.
use std::collections::HashMap;
use std::path::Path;

use chematic_core::Molecule;
use chematic_smarts::{MatchConfig, find_matches_with_config, parse_smarts};
use chematic_smiles::{SmilesError, canonical_smiles, parse, parse_lone_pair_as_hydrogen};

type Row = HashMap<String, String>;
type Reader = fn(&str) -> Result<Molecule, SmilesError>;

fn table(name: &str) -> Vec<Row> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/stereo_omitted_ligand")
        .join(name);
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().map(|line| line.split('\t'));
    let names: Vec<&str> = lines.next().unwrap().collect();
    lines
        .map(|values| {
            names
                .iter()
                .zip(values)
                .map(|(name, value)| ((*name).to_owned(), value.to_owned()))
                .collect()
        })
        .collect()
}

/// The recorded chematic result of each case.
fn recorded() -> HashMap<String, String> {
    table("results.tsv")
        .into_iter()
        .map(|row| (row["id"].clone(), row["chematic"].clone()))
        .collect()
}

fn mirror(text: &str) -> String {
    text.replace("@@", "!").replace('@', "@@").replace('!', "@")
}

fn matches(smarts: &str, smiles: &str) -> bool {
    let config = MatchConfig {
        use_chirality: true,
        ..Default::default()
    };
    let query = parse_smarts(smarts).unwrap();
    !find_matches_with_config(&query, &parse(smiles).unwrap(), &config).is_empty()
}

fn read_smiles(read: Reader, text: &str, row: &Row) -> &'static str {
    let key = |smiles: &str| canonical_smiles(&read(smiles).unwrap());
    let input = key(text);
    match (input == key(&row["form_1"]), input == key(&row["form_2"])) {
        (true, false) => "form_1",
        (false, true) => "form_2",
        _ => "unspecified",
    }
}

fn read_smarts(text: &str, row: &Row) -> &'static str {
    match (matches(text, &row["form_1"]), matches(text, &row["form_2"])) {
        (true, true) => "both",
        (true, false) => "form_1",
        (false, true) => "form_2",
        (false, false) => "neither",
    }
}

fn swapped(result: &str) -> &str {
    match result {
        "form_1" => "form_2",
        "form_2" => "form_1",
        other => other,
    }
}

#[test]
fn smiles_and_smarts_read_as_recorded() {
    let recorded = recorded();
    for row in table("cases.tsv") {
        let read = |text: &str| match row["kind"].as_str() {
            "smiles" => read_smiles(parse, text, &row),
            _ => read_smarts(text, &row),
        };
        let expected = recorded[&row["id"]].as_str();
        assert_eq!(read(&row["input"]), expected, "{}", row["id"]);
        let mirrored = read(&mirror(&row["input"]));
        assert_eq!(mirrored, swapped(expected), "{} mirrored", row["id"]);
    }
}

#[test]
fn pairs_match_as_recorded() {
    let recorded = recorded();
    for row in table("pairs.tsv") {
        let expected = recorded[&row["id"]] == "match";
        let found = matches(&row["smarts"], &row["smiles"]);
        assert_eq!(found, expected, "{}", row["id"]);
    }
}

#[test]
fn the_hydrogen_like_reader_puts_the_omitted_ligand_at_the_centre() {
    for row in table("cases.tsv") {
        if row["kind"] == "smiles" {
            let result = read_smiles(parse_lone_pair_as_hydrogen, &row["input"], &row);
            assert_eq!(result, row["at_centre"], "{}", row["id"]);
        }
    }
}
