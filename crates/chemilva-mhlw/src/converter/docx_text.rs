//! Body text of a DOCX file.
//!
//! Paragraphs become lines and table rows become tab-separated lines. Runs
//! inside hyperlinks, content controls, simple fields and tracked insertions
//! are read; tracked deletions are not. Headers, footers, footnotes, comments
//! and text boxes are not read.

use std::io::Read;
use std::path::Path;

use roxmltree::Node;

use super::office::push_row;
use crate::error::SdsError;

const MAX_DOCUMENT_XML: u64 = 100 * 1024 * 1024;
const MAX_DEPTH: usize = 64;

pub(crate) fn body_text(path: &Path) -> Result<String, SdsError> {
    let open = |e: String| SdsError::Docx(format!("open failed: {e}"));
    let file = std::fs::File::open(path).map_err(|e| open(e.to_string()))?;
    let mut archive = zip::ZipArchive::new(file).map_err(|e| open(e.to_string()))?;
    let mut xml = String::new();
    archive
        .by_name("word/document.xml")
        .map_err(|e| open(e.to_string()))?
        .take(MAX_DOCUMENT_XML)
        .read_to_string(&mut xml)
        .map_err(|e| open(e.to_string()))?;
    let document = roxmltree::Document::parse(&xml)
        .map_err(|e| SdsError::Docx(format!("parse failed: {e}")))?;
    let Some(body) = children(document.root_element(), "body").next() else {
        return Err(SdsError::Docx("parse failed: no document body".into()));
    };
    Ok(blocks(body, 0).join("\r\n"))
}

fn word_name<'a>(node: Node<'a, '_>) -> Option<&'a str> {
    let namespace = node.tag_name().namespace()?;
    namespace
        .contains("wordprocessingml")
        .then(|| node.tag_name().name())
}

fn children<'a, 'i: 'a>(
    node: Node<'a, 'i>,
    name: &'static str,
) -> impl Iterator<Item = Node<'a, 'i>> {
    node.children().filter(move |n| word_name(*n) == Some(name))
}

/// Paragraphs and table rows among the children of `node`.
fn blocks(node: Node, depth: usize) -> Vec<String> {
    if depth > MAX_DEPTH {
        return Vec::new();
    }
    let mut out = Vec::new();
    for child in node.children() {
        match word_name(child) {
            Some("p") => out.push(inline(child, depth + 1)),
            Some("tbl") => table(child, depth + 1, &mut out),
            Some("sdt" | "sdtContent" | "customXml" | "ins" | "moveTo") => {
                out.extend(blocks(child, depth + 1));
            }
            _ => {}
        }
    }
    out
}

/// One line per row that has any text. A cell's paragraphs and nested rows
/// are joined with spaces.
fn table(node: Node, depth: usize, out: &mut Vec<String>) {
    for row in wrapped(node, "tr") {
        let cells: Vec<String> = wrapped(row, "tc")
            .into_iter()
            .map(|cell| blocks(cell, depth + 1).join("\n"))
            .collect();
        let mut line = String::new();
        push_row(cells, &mut line);
        if !line.is_empty() {
            line.pop();
            out.push(line);
        }
    }
}

/// Children called `name`, also inside content controls and tracked insertions.
fn wrapped<'a, 'i: 'a>(node: Node<'a, 'i>, name: &'static str) -> Vec<Node<'a, 'i>> {
    let mut found = Vec::new();
    let mut stack: Vec<Node> = node.children().rev().collect();
    while let Some(next) = stack.pop() {
        match word_name(next) {
            Some(n) if n == name => found.push(next),
            Some("sdt" | "sdtContent" | "customXml" | "ins" | "moveTo") => {
                stack.extend(next.children().rev());
            }
            _ => {}
        }
    }
    found
}

/// Text of the runs of a paragraph or an inline container.
fn inline(node: Node, depth: usize) -> String {
    if depth > MAX_DEPTH {
        return String::new();
    }
    node.children()
        .filter_map(|child| match word_name(child)? {
            "r" => Some(run(child)),
            // A block-level content control may sit inside an inline one.
            "p" => Some(inline(child, depth + 1)),
            "hyperlink" | "sdt" | "sdtContent" | "customXml" | "smartTag" | "fldSimple" | "ins"
            | "moveTo" | "dir" | "bdo" => Some(inline(child, depth + 1)),
            _ => None,
        })
        .collect()
}

fn run(node: Node) -> String {
    let mut out = String::new();
    for child in node.children() {
        match word_name(child) {
            Some("t" | "instrText") => out.extend(
                child
                    .children()
                    .filter(Node::is_text)
                    .filter_map(|n| n.text()),
            ),
            Some("tab") => out.push('\t'),
            Some("br" | "cr") => out.push('\n'),
            Some("noBreakHyphen") => out.push('-'),
            _ => {}
        }
    }
    out
}
