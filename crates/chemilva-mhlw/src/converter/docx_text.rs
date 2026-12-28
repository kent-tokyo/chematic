//! Body text of a DOCX file.
//!
//! Selects the same content as the `docx-rust` reader that `sdsforge` used:
//! body and content-control paragraphs, their runs, hyperlinks (only the last
//! direct run, plus right-to-left runs) and inline content controls. Tables,
//! tracked insertions, simple fields, tabs and breaks are not read.

use std::io::Read;
use std::path::Path;

use roxmltree::Node;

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
    let blocks: Vec<String> = body
        .children()
        .filter_map(|node| match word_name(node)? {
            "p" => Some(paragraph(node, 0)),
            "sdt" => Some(content_control(node, 0)),
            _ => None,
        })
        .collect();
    Ok(blocks.join("\r\n"))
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

fn paragraph(node: Node, depth: usize) -> String {
    node.children()
        .filter_map(|child| match word_name(child)? {
            "r" => Some(run(child)),
            "hyperlink" => Some(hyperlink(child)),
            "sdt" => Some(content_control(child, depth + 1)),
            _ => None,
        })
        .collect()
}

fn content_control(node: Node, depth: usize) -> String {
    if depth > MAX_DEPTH {
        return String::new();
    }
    children(node, "sdtContent")
        .flat_map(|content| content.children())
        .filter_map(|child| match word_name(child)? {
            "p" => Some(paragraph(child, depth)),
            "sdt" => Some(content_control(child, depth + 1)),
            "r" => Some(run(child)),
            _ => None,
        })
        .collect()
}

fn hyperlink(node: Node) -> String {
    let mut out = children(node, "r").last().map(run).unwrap_or_default();
    if let Some(direction) = children(node, "dir").last() {
        out.extend(children(direction, "r").map(run));
    }
    out
}

fn run(node: Node) -> String {
    node.children()
        .filter(|n| matches!(word_name(*n), Some("t" | "instrText")))
        .flat_map(|text| {
            text.children()
                .filter(Node::is_text)
                .filter_map(|n| n.text())
        })
        .collect()
}
