//! SDS data as Markdown, plain text or an XLSX sheet.
//!
//! The three share one list of items, which follows the section order and the
//! localized labels of the DOCX renderer.

use std::fmt::Write as _;
use std::io::{Cursor, Write as _};

use serde_json::Value;
use zip::write::SimpleFileOptions;

use super::generator::{
    lang_index, section_name, translate_key, DOCUMENT_TITLE, SECTION_KEYS, TRANSPARENT_KEYS,
};
use crate::error::SdsError;
use crate::language::Language;
use crate::schema::SdsRoot;

/// One value and the labels that lead to it.
struct Item {
    path: Vec<String>,
    value: String,
}

struct Section {
    /// `None` for the datasheet metadata that precedes the numbered sections.
    heading: Option<String>,
    items: Vec<Item>,
}

fn sections(sds: &SdsRoot, lang: Language) -> Result<Vec<Section>, SdsError> {
    let root = serde_json::to_value(sds)
        .map_err(|e| SdsError::Extract(format!("SDS serialize error: {e}")))?;
    let mut out = Vec::new();
    if let Some(datasheet) = root.get("Datasheet") {
        out.push(section(None, Some(datasheet), lang));
    }
    for (i, key) in SECTION_KEYS.iter().enumerate() {
        let heading = format!("{}. {}", i + 1, section_name(i, lang));
        out.push(section(Some(heading), root.get(*key), lang));
    }
    Ok(out)
}

fn section(heading: Option<String>, value: Option<&Value>, lang: Language) -> Section {
    let mut items = Vec::new();
    if let Some(value) = value {
        collect(value, &mut Vec::new(), lang, &mut items);
    }
    Section { heading, items }
}

fn scalar(value: &Value) -> Option<String> {
    match value {
        Value::String(s) => Some(s.clone()),
        Value::Number(n) => Some(n.to_string()),
        Value::Bool(b) => Some(b.to_string()),
        _ => None,
    }
}

fn push_item(path: &[String], value: &str, out: &mut Vec<Item>) {
    let value = value
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .collect::<Vec<_>>()
        .join("\n");
    if !value.is_empty() {
        out.push(Item {
            path: path.to_vec(),
            value,
        });
    }
}

fn collect(value: &Value, path: &mut Vec<String>, lang: Language, out: &mut Vec<Item>) {
    match value {
        Value::Object(map) => {
            for (key, child) in map {
                let unlabelled = key == "FullText"
                    || key == "AdditionalInfo"
                    || TRANSPARENT_KEYS.contains(&key.as_str());
                if unlabelled {
                    collect(child, path, lang, out);
                } else {
                    path.push(translate_key(key, lang));
                    collect(child, path, lang, out);
                    path.pop();
                }
            }
        }
        Value::Array(entries) => collect_array(entries, path, lang, out),
        other => push_item(path, &scalar(other).unwrap_or_default(), out),
    }
}

fn collect_array(entries: &[Value], path: &mut Vec<String>, lang: Language, out: &mut Vec<Item>) {
    let scalars: Vec<String> = entries.iter().filter_map(scalar).collect();
    push_item(path, &scalars.join("\n"), out);
    let nested: Vec<&Value> = entries.iter().filter(|e| scalar(e).is_none()).collect();
    for (i, entry) in nested.iter().enumerate() {
        if nested.len() > 1 {
            path.push(format!("[{}]", i + 1));
            collect(entry, path, lang, out);
            path.pop();
        } else {
            collect(entry, path, lang, out);
        }
    }
}

/// Plain text: headings, then `label / label: value` lines.
pub fn render_text(sds: &SdsRoot, lang: Language) -> Result<String, SdsError> {
    let mut out = format!("{}\n", DOCUMENT_TITLE[lang_index(lang)]);
    for section in sections(sds, lang)? {
        out.push('\n');
        if let Some(heading) = &section.heading {
            let _ = writeln!(out, "{heading}");
        }
        for item in &section.items {
            let value = item.value.replace('\n', "\n    ");
            if item.path.is_empty() {
                let _ = writeln!(out, "  {value}");
            } else {
                let _ = writeln!(out, "  {}: {value}", item.path.join(" / "));
            }
        }
    }
    Ok(out)
}

fn markdown_escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        if matches!(
            c,
            '\\' | '`' | '*' | '_' | '[' | ']' | '<' | '>' | '#' | '|' | '&' | '~'
        ) {
            out.push('\\');
        }
        out.push(c);
    }
    // A value must not start a nested list.
    if out.starts_with(['-', '+']) {
        out.insert(0, '\\');
    } else if let Some(end) = out.find(|c: char| !c.is_ascii_digit()) {
        if end > 0 && out[end..].starts_with(['.', ')']) {
            out.insert(end, '\\');
        }
    }
    out
}

/// Markdown: one heading per section and one list item per value.
pub fn render_markdown(sds: &SdsRoot, lang: Language) -> Result<String, SdsError> {
    let mut out = format!("# {}\n", DOCUMENT_TITLE[lang_index(lang)]);
    for section in sections(sds, lang)? {
        out.push('\n');
        if let Some(heading) = &section.heading {
            let _ = writeln!(out, "## {heading}\n");
        }
        for item in &section.items {
            // A trailing backslash is a line break inside the list item.
            let value = item
                .value
                .lines()
                .map(markdown_escape)
                .collect::<Vec<_>>()
                .join("\\\n  ");
            if item.path.is_empty() {
                let _ = writeln!(out, "- {value}");
            } else {
                let label = markdown_escape(&item.path.join(" / "));
                let _ = writeln!(out, "- **{label}:** {value}");
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// XLSX
// ---------------------------------------------------------------------------

const XML_HEAD: &str = r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?>"#;
const CONTENT_TYPES: &str = r#"<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/><Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/></Types>"#;
const PACKAGE_RELS: &str = r#"<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>"#;
const WORKBOOK: &str = r#"<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="SDS" sheetId="1" r:id="rId1"/></sheets></workbook>"#;
const WORKBOOK_RELS: &str = r#"<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>"#;
/// Style 0 is the default, 1 wraps text and 2 is a bold wrapped header.
const STYLES: &str = r#"<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts><fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills><borders count="1"><border/></borders><cellStyleXfs count="1"><xf/></cellStyleXfs><cellXfs count="3"><xf/><xf applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf><xf fontId="1" applyFont="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf></cellXfs></styleSheet>"#;
/// Longest text Excel accepts in one cell, in UTF-16 units.
const MAX_CELL: usize = 32_767;

fn cell_xml(text: &str, style: u8, out: &mut String) {
    let _ = write!(
        out,
        r#"<c t="inlineStr" s="{style}"><is><t xml:space="preserve">"#
    );
    let mut units = 0;
    for c in text.chars() {
        units += c.len_utf16();
        if units > MAX_CELL {
            break;
        }
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '\t' | '\n' => out.push(c),
            // Not allowed in XML.
            c if c < ' ' || matches!(c, '\u{fffe}' | '\u{ffff}') => {}
            c => out.push(c),
        }
    }
    out.push_str("</t></is></c>");
}

fn row_xml(cells: [&str; 3], style: u8, out: &mut String) {
    out.push_str("<row>");
    for text in cells {
        cell_xml(text, style, out);
    }
    out.push_str("</row>");
}

fn sheet_xml(sections: &[Section]) -> String {
    let mut out = String::from(
        r#"<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" state="frozen"/></sheetView></sheetViews><cols><col min="1" max="1" width="34" customWidth="1"/><col min="2" max="2" width="44" customWidth="1"/><col min="3" max="3" width="80" customWidth="1"/></cols><sheetData>"#,
    );
    row_xml(["Section", "Item", "Value"], 2, &mut out);
    for section in sections {
        let heading = section.heading.as_deref().unwrap_or_default();
        if section.items.is_empty() {
            row_xml([heading, "", ""], 1, &mut out);
        }
        for item in &section.items {
            row_xml([heading, &item.path.join(" / "), &item.value], 1, &mut out);
        }
    }
    out.push_str("</sheetData></worksheet>");
    out
}

fn pack(sheet: &str) -> zip::result::ZipResult<Vec<u8>> {
    let mut zip = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let options = SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);
    for (name, content) in [
        ("[Content_Types].xml", CONTENT_TYPES),
        ("_rels/.rels", PACKAGE_RELS),
        ("xl/workbook.xml", WORKBOOK),
        ("xl/_rels/workbook.xml.rels", WORKBOOK_RELS),
        ("xl/styles.xml", STYLES),
        ("xl/worksheets/sheet1.xml", sheet),
    ] {
        zip.start_file(name, options)?;
        zip.write_all(XML_HEAD.as_bytes())?;
        zip.write_all(content.as_bytes())?;
    }
    Ok(zip.finish()?.into_inner())
}

/// An XLSX workbook with one sheet of section, item and value columns.
/// Text is always stored as a string, never as a formula.
pub fn render_xlsx(sds: &SdsRoot, lang: Language) -> Result<Vec<u8>, SdsError> {
    pack(&sheet_xml(&sections(sds, lang)?))
        .map_err(|e| SdsError::Extract(format!("XLSX render error: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> SdsRoot {
        serde_json::from_str(include_str!("../../../../tests/chemilva/mhlw/ethanol.json")).unwrap()
    }

    #[test]
    fn markdown_and_text_list_every_section() {
        let markdown = render_markdown(&sample(), Language::English).unwrap();
        assert!(markdown.starts_with("# Safety Data Sheet\n"));
        assert_eq!(markdown.matches("\n## ").count(), SECTION_KEYS.len());
        let text = render_text(&sample(), Language::Japanese).unwrap();
        assert!(text.starts_with("安全データシート\n"));
        assert!(text.contains("16. その他の情報"));
    }

    #[test]
    fn markdown_characters_in_values_are_escaped() {
        assert_eq!(markdown_escape("a*b <x> [y]"), r"a\*b \<x\> \[y\]");
        assert_eq!(markdown_escape("- item"), r"\- item");
        assert_eq!(markdown_escape("1. one"), r"1\. one");
        assert_eq!(markdown_escape("10 mg"), "10 mg");
    }

    #[test]
    fn xlsx_is_readable_and_keeps_formulas_as_text() {
        let mut sds = serde_json::to_value(sample()).unwrap();
        sds["Identification"]["TradeProductIdentity"]["TradeNameJP"] = "=1+1 <&>".into();
        let sds: SdsRoot = serde_json::from_value(sds).unwrap();
        let bytes = render_xlsx(&sds, Language::Japanese).unwrap();
        let file = tempfile::Builder::new().suffix(".xlsx").tempfile().unwrap();
        std::fs::write(file.path(), bytes).unwrap();
        let text = super::super::extractor::extract_text_from_xlsx(file.path()).unwrap();
        assert!(text.starts_with("Section\tItem\tValue\n"));
        assert!(text.contains("=1+1 <&>"), "{text}");
    }
}
