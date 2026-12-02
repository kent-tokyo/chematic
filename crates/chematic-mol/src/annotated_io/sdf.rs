//! SDF records <-> [`AnnotatedMolecule`]s, SD data items as molecule
//! properties.

use chematic_core::annotated::AnnotatedMolecule;

use super::{
    AnnotatedIoError, COMMENT_PROPERTY, NAME_PROPERTY, Omission, read_annotated_mol,
    write_annotated_mol,
};
use crate::mol2000::MolFormat;

/// Read every record of an SD file. Record `i` gets source input `i`; its
/// SD data items become molecule properties in file order (a repeated item
/// name keeps its last value).
pub fn read_annotated_sdf(input: &str) -> Result<Vec<AnnotatedMolecule>, AnnotatedIoError> {
    let mut docs = Vec::new();
    let mut record: Vec<&str> = Vec::new();
    for line in input.lines() {
        if line.trim_end() == "$$$$" {
            push_record(&mut docs, &record)?;
            record.clear();
        } else {
            record.push(line);
        }
    }
    push_record(&mut docs, &record)?;
    Ok(docs)
}

fn push_record(docs: &mut Vec<AnnotatedMolecule>, lines: &[&str]) -> Result<(), AnnotatedIoError> {
    if lines.iter().all(|l| l.trim().is_empty()) {
        return Ok(());
    }
    let end = lines
        .iter()
        .position(|l| l.trim_end_matches('\r').starts_with("M  END"))
        .map_or(lines.len(), |p| p + 1);
    let block = lines[..end].join("\n") + "\n";
    let mut doc = read_annotated_mol(&block, docs.len() as u32)?;
    for (key, value) in data_items(&lines[end..]) {
        doc.set_property(key, value);
    }
    docs.push(doc);
    Ok(())
}

/// `> <name>` headers, each followed by value lines up to a blank line.
fn data_items(lines: &[&str]) -> Vec<(String, String)> {
    let mut items = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let header = lines[i].trim_end_matches('\r');
        i += 1;
        let Some(name) = header
            .strip_prefix('>')
            .and_then(|h| h.split_once('<'))
            .and_then(|(_, rest)| rest.split_once('>'))
            .map(|(name, _)| name)
        else {
            continue;
        };
        let mut value = Vec::new();
        while i < lines.len() && !lines[i].trim_end_matches('\r').is_empty() {
            value.push(lines[i].trim_end_matches('\r'));
            i += 1;
        }
        items.push((name.to_owned(), value.join("\n")));
    }
    items
}

/// A written SD file plus, per record, what it could not carry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotatedSdfWrite {
    pub text: String,
    /// `(record index, omission)`.
    pub omitted: Vec<(usize, Omission)>,
}

/// Write `docs` as an SD file, each MOL block in `format`, every molecule
/// property except `_Name` / `_MolFileComments` as an SD data item.
pub fn write_annotated_sdf(
    docs: &[AnnotatedMolecule],
    format: MolFormat,
) -> Result<AnnotatedSdfWrite, AnnotatedIoError> {
    let mut text = String::new();
    let mut omitted = Vec::new();
    for (index, doc) in docs.iter().enumerate() {
        let written = write_annotated_mol(doc, format)?;
        text.push_str(&written.text);
        omitted.extend(
            written
                .omitted
                .into_iter()
                .filter(|o| {
                    !matches!(o, Omission::Property(key) if key != NAME_PROPERTY && key != COMMENT_PROPERTY)
                })
                .map(|o| (index, o)),
        );
        for (key, value) in doc.properties() {
            if key == NAME_PROPERTY || key == COMMENT_PROPERTY {
                continue;
            }
            let representable = !key.is_empty()
                && !key.contains(['<', '>', '\n', '\r'])
                && (value.is_empty()
                    || !value.split('\n').any(|line| {
                        line.is_empty() || line.ends_with('\r') || line.trim_end() == "$$$$"
                    }));
            if !representable {
                omitted.push((index, Omission::Property(key.clone())));
                continue;
            }
            text.push_str(&format!("> <{key}>\n{value}\n\n"));
        }
        text.push_str("$$$$\n");
    }
    Ok(AnnotatedSdfWrite { text, omitted })
}
