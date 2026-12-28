//! The small part of WordprocessingML that SDS rendering needs.
//!
//! Writes the same archive entries as `docx-rs` 0.4.22, which `sdsforge` used
//! (see `docx_parts/NOTICE`).

use std::fmt::Write as _;
use std::io::{Seek, Write};

use zip::write::SimpleFileOptions;

macro_rules! part {
    ($name:literal) => {
        include_str!(concat!("docx_parts/", $name))
    };
}

/// Entries before and after `word/document.xml`, in archive order.
const BEFORE: &[(&str, &str)] = &[
    ("[Content_Types].xml", part!("[Content_Types].xml")),
    ("_rels/.rels", part!("package.rels")),
    ("docProps/app.xml", part!("app.xml")),
    ("docProps/core.xml", part!("core.xml")),
    ("docProps/custom.xml", part!("custom.xml")),
    ("word/_rels/document.xml.rels", part!("document.xml.rels")),
];
const AFTER: &[(&str, &str)] = &[
    ("word/styles.xml", part!("styles.xml")),
    ("word/settings.xml", part!("settings.xml")),
    ("word/fontTable.xml", part!("fontTable.xml")),
    ("word/comments.xml", part!("comments.xml")),
    ("word/numbering.xml", part!("numbering.xml")),
    ("word/commentsExtended.xml", part!("commentsExtended.xml")),
    ("word/footnotes.xml", part!("footnotes.xml")),
];

pub(crate) struct Docx {
    body: Vec<Block>,
}

enum Block {
    Paragraph(Paragraph),
    Table(Table),
}

#[derive(Default)]
pub(crate) struct Paragraph {
    indent: Option<i32>,
    runs: Vec<Run>,
}

#[derive(Default)]
pub(crate) struct Run {
    text: String,
    bold: bool,
    size: Option<u32>,
}

pub(crate) struct Table(Vec<TableRow>);

pub(crate) struct TableRow(Vec<TableCell>);

pub(crate) struct TableCell {
    width: usize,
    fill: Option<&'static str>,
    paragraph: Paragraph,
}

impl Run {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn add_text(mut self, text: impl AsRef<str>) -> Self {
        for c in text.as_ref().chars() {
            match c {
                '&' => self.text.push_str("&amp;"),
                '<' => self.text.push_str("&lt;"),
                '>' => self.text.push_str("&gt;"),
                '"' => self.text.push_str("&quot;"),
                '\'' => self.text.push_str("&apos;"),
                '\n' => self
                    .text
                    .push_str(r#"</w:t><w:br /><w:t xml:space="preserve">"#),
                '\r' => {}
                _ => self.text.push(c),
            }
        }
        self
    }

    pub(crate) fn bold(mut self) -> Self {
        self.bold = true;
        self
    }

    /// Font size in half-points.
    pub(crate) fn size(mut self, size: u32) -> Self {
        self.size = Some(size);
        self
    }
}

impl Paragraph {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn add_run(mut self, run: Run) -> Self {
        self.runs.push(run);
        self
    }

    /// Left indent in twips.
    pub(crate) fn indent(mut self, left: i32) -> Self {
        self.indent = Some(left);
        self
    }
}

impl TableCell {
    pub(crate) fn new(width: usize, paragraph: Paragraph) -> Self {
        Self {
            width,
            fill: None,
            paragraph,
        }
    }

    pub(crate) fn fill(mut self, color: &'static str) -> Self {
        self.fill = Some(color);
        self
    }
}

impl TableRow {
    pub(crate) fn new(cells: Vec<TableCell>) -> Self {
        Self(cells)
    }
}

impl Table {
    pub(crate) fn new(rows: Vec<TableRow>) -> Self {
        Self(rows)
    }
}

impl Docx {
    pub(crate) fn new() -> Self {
        Self { body: Vec::new() }
    }

    pub(crate) fn add_paragraph(mut self, paragraph: Paragraph) -> Self {
        self.body.push(Block::Paragraph(paragraph));
        self
    }

    pub(crate) fn add_table(mut self, table: Table) -> Self {
        self.body.push(Block::Table(table));
        self
    }

    pub(crate) fn document_xml(&self) -> String {
        let mut out = String::from(part!("document-head.xml"));
        let mut id = 0u32;
        for block in &self.body {
            match block {
                Block::Paragraph(p) => write_paragraph(&mut out, p, &mut id),
                Block::Table(table) => write_table(&mut out, table, &mut id),
            }
        }
        out.push_str(part!("document-tail.xml"));
        out
    }

    pub(crate) fn pack(&self, writer: impl Write + Seek) -> zip::result::ZipResult<()> {
        let mut zip = zip::ZipWriter::new(writer);
        for directory in ["word/", "word/_rels", "_rels/", "docProps/"] {
            zip.add_directory(directory, SimpleFileOptions::default())?;
        }
        let options = SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Stored)
            .unix_permissions(0o755);
        let document = self.document_xml();
        let entries = BEFORE
            .iter()
            .copied()
            .chain([("word/document.xml", document.as_str())])
            .chain(AFTER.iter().copied());
        for (name, content) in entries {
            zip.start_file(name, options)?;
            zip.write_all(content.as_bytes())?;
        }
        zip.finish()?;
        Ok(())
    }
}

// `write!` to a `String` cannot fail.
fn write_paragraph(out: &mut String, paragraph: &Paragraph, id: &mut u32) {
    *id += 1;
    let _ = write!(out, r#"<w:p w14:paraId="{id:08x}"><w:pPr><w:rPr />"#);
    if let Some(left) = paragraph.indent {
        let _ = write!(out, r#"<w:ind w:left="{left}" w:right="0" />"#);
    }
    out.push_str("</w:pPr>");
    for run in &paragraph.runs {
        write_run(out, run);
    }
    out.push_str("</w:p>");
}

fn write_run(out: &mut String, run: &Run) {
    out.push_str("<w:r>");
    if run.bold || run.size.is_some() {
        out.push_str("<w:rPr>");
        if let Some(size) = run.size {
            let _ = write!(out, r#"<w:sz w:val="{size}" /><w:szCs w:val="{size}" />"#);
        }
        if run.bold {
            out.push_str("<w:b /><w:bCs />");
        }
        out.push_str("</w:rPr>");
    } else {
        out.push_str("<w:rPr />");
    }
    let _ = write!(out, r#"<w:t xml:space="preserve">{}</w:t></w:r>"#, run.text);
}

fn write_table(out: &mut String, table: &Table, id: &mut u32) {
    out.push_str(part!("table-head.xml"));
    for row in &table.0 {
        out.push_str("<w:tr><w:trPr />");
        for cell in &row.0 {
            let _ = write!(
                out,
                r#"<w:tc><w:tcPr><w:tcW w:w="{}" w:type="dxa" />"#,
                cell.width
            );
            if let Some(fill) = cell.fill {
                let _ = write!(
                    out,
                    r#"<w:shd w:val="clear" w:color="auto" w:fill="{fill}" />"#
                );
            }
            out.push_str("</w:tcPr>");
            write_paragraph(out, &cell.paragraph, id);
            out.push_str("</w:tc>");
        }
        out.push_str("</w:tr>");
    }
    out.push_str("</w:tbl>");
}
