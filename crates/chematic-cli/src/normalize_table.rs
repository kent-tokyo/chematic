//! Streaming table normalization. Each record retains all original fields.
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

const ADDED: [&str; 6] = [
    "canonical_smiles",
    "parent_smiles",
    "tautomer_smiles",
    "identity_key",
    "status",
    "diagnostics",
];

pub(super) fn run(
    input: &Path,
    output: &Path,
    column: &str,
    format: &str,
    fields: &[String],
) -> Result<(), String> {
    if input != Path::new("-")
        && output != Path::new("-")
        && matches!((input.canonicalize(), output.canonicalize()), (Ok(a), Ok(b)) if a == b)
    {
        return Err("input and output refer to the same file".into());
    }
    let reader: Box<dyn Read> = if input == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(input).map_err(|e| format!("open input: {e}"))?)
    };
    let delimiter = if format == "csv" { b',' } else { b'\t' };
    let (headers, rows): (
        csv::StringRecord,
        Box<dyn Iterator<Item = Result<csv::StringRecord, String>>>,
    ) = if format == "smi" {
        if column != "smiles" {
            return Err("SMILES line input uses the column name smiles".into());
        }
        let rows = BufReader::new(reader).lines().map(|line| {
            let line = line.map_err(|e| format!("read line: {e}"))?;
            let smiles = line.split_whitespace().next().unwrap_or("");
            Ok(csv::StringRecord::from(vec![smiles, line.as_str()]))
        });
        (
            csv::StringRecord::from(vec!["smiles", "original_line"]),
            Box::new(rows),
        )
    } else {
        let mut table = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .from_reader(BufReader::new(reader));
        let headers = table
            .headers()
            .map_err(|e| format!("read header: {e}"))?
            .clone();
        (
            headers,
            Box::new(
                table
                    .into_records()
                    .map(|r| r.map_err(|e| format!("read record: {e}"))),
            ),
        )
    };
    let matches: Vec<_> = headers
        .iter()
        .enumerate()
        .filter(|(_, h)| *h == column)
        .map(|(i, _)| i)
        .collect();
    if matches.len() != 1 {
        return Err(format!(
            "expected exactly one SMILES column named {column:?}"
        ));
    }
    let mut selected: Vec<&str> = fields.iter().map(String::as_str).collect();
    selected.extend(["status", "diagnostics"]);
    if selected
        .iter()
        .enumerate()
        .any(|(i, v)| selected[..i].contains(v))
    {
        return Err("duplicate output column requested".into());
    }
    if headers.iter().any(|h| selected.contains(&h)) {
        return Err("input already contains a requested output column".into());
    }
    let mut temporary = if output == Path::new("-") {
        None
    } else {
        let parent = output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        Some(
            tempfile::NamedTempFile::new_in(parent)
                .map_err(|e| format!("create temporary output: {e}"))?,
        )
    };
    let writer: Box<dyn Write + '_> = match temporary.as_mut() {
        Some(file) => Box::new(file.as_file_mut()),
        None => Box::new(io::stdout()),
    };
    let mut writer = csv::WriterBuilder::new()
        .delimiter(delimiter)
        .from_writer(BufWriter::new(writer));
    writer
        .write_record(headers.iter().chain(selected.iter().copied()))
        .map_err(|e| e.to_string())?;
    for row in rows {
        let row = row?;
        let smiles = &row[matches[0]];
        let values = match super::parse_cli_smiles(smiles) {
            Ok(mol) => {
                let parent = (selected.contains(&"parent_smiles")
                    || selected.contains(&"tautomer_smiles"))
                .then(|| chematic_chem::fragment_parent(&mol).0);
                let tautomer = selected
                    .contains(&"tautomer_smiles")
                    .then(|| chematic_chem::canonical_tautomer(parent.as_ref().unwrap()));
                let key = selected
                    .contains(&"identity_key")
                    .then(|| chematic_smiles::canonical_smiles_stable_key(&mol));
                let diagnostic = if matches!(key, Some(None)) {
                    "stable identity key unavailable"
                } else {
                    ""
                };
                [
                    if selected.contains(&"canonical_smiles") {
                        chematic_smiles::canonical_smiles(&mol)
                    } else {
                        String::new()
                    },
                    parent
                        .as_ref()
                        .map(chematic_smiles::canonical_smiles)
                        .unwrap_or_default(),
                    tautomer
                        .as_ref()
                        .map(chematic_smiles::canonical_smiles)
                        .unwrap_or_default(),
                    key.clone().flatten().unwrap_or_default(),
                    if matches!(key, Some(None)) {
                        "warning"
                    } else {
                        "ok"
                    }
                    .into(),
                    diagnostic.into(),
                ]
            }
            Err(e) => [
                String::new(),
                String::new(),
                String::new(),
                String::new(),
                "error".into(),
                e.to_string(),
            ],
        };
        let selected_values = selected.iter().map(|name| {
            values[ADDED
                .iter()
                .position(|n| n == name)
                .expect("validated field")]
            .as_str()
        });
        writer
            .write_record(row.iter().chain(selected_values))
            .map_err(|e| e.to_string())?;
    }
    writer.flush().map_err(|e| e.to_string())?;
    drop(writer);
    if let Some(file) = temporary {
        file.persist(output)
            .map_err(|e| format!("replace output: {e}"))?;
    }
    Ok(())
}
