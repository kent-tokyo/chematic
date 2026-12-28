//! Text of OpenDocument text (ODT) and PowerPoint (PPTX) files.
//!
//! Paragraphs become lines and table rows become tab-separated lines. ODT
//! tracked deletions and comments, and PPTX speaker notes, are not read.

use std::io::{Read, Seek};
use std::path::Path;

use roxmltree::{Document, Node};
use zip::ZipArchive;

use crate::error::SdsError;

const MAX_XML: u64 = 100 * 1024 * 1024;
const MAX_DEPTH: usize = 64;

fn open(path: &Path) -> Result<ZipArchive<std::fs::File>, SdsError> {
    let file = std::fs::File::open(path)?;
    ZipArchive::new(file).map_err(|e| SdsError::Extract(format!("open failed: {e}")))
}

fn entry<R: Read + Seek>(archive: &mut ZipArchive<R>, name: &str) -> Result<String, SdsError> {
    let mut xml = String::new();
    archive
        .by_name(name)
        .map_err(|e| SdsError::Extract(format!("{name}: {e}")))?
        .take(MAX_XML)
        .read_to_string(&mut xml)
        .map_err(|e| SdsError::Extract(format!("{name}: {e}")))?;
    Ok(xml)
}

fn parse<'a>(xml: &'a str, name: &str) -> Result<Document<'a>, SdsError> {
    Document::parse(xml).map_err(|e| SdsError::Extract(format!("{name}: {e}")))
}

/// Local name of an element whose namespace contains `namespace`.
fn name_in<'a>(node: Node<'a, '_>, namespace: &str) -> Option<&'a str> {
    node.tag_name()
        .namespace()?
        .contains(namespace)
        .then(|| node.tag_name().name())
}

pub(super) fn push_row(cells: Vec<String>, out: &mut String) {
    let cells: Vec<String> = cells
        .iter()
        .map(|c| c.split('\n').filter(|l| !l.is_empty()).collect::<Vec<_>>())
        .map(|lines| lines.join(" ").trim().to_string())
        .filter(|c| !c.is_empty())
        .collect();
    if !cells.is_empty() {
        out.push_str(&cells.join("\t"));
        out.push('\n');
    }
}

// ---------------------------------------------------------------------------
// ODT
// ---------------------------------------------------------------------------

pub(crate) fn odt_text(path: &Path) -> Result<String, SdsError> {
    let xml = entry(&mut open(path)?, "content.xml")?;
    let document = parse(&xml, "content.xml")?;
    let mut out = String::new();
    odt_blocks(document.root_element(), 0, &mut out);
    Ok(out)
}

fn odt_blocks(node: Node, depth: usize, out: &mut String) {
    if depth > MAX_DEPTH {
        return;
    }
    match name_in(node, "opendocument:xmlns:text:") {
        Some("p" | "h") => {
            odt_inline(node, depth, out);
            out.push('\n');
            return;
        }
        Some("tracked-changes") => return,
        _ => {}
    }
    if name_in(node, "opendocument:xmlns:table:") == Some("table-row") {
        let cells = node
            .children()
            .filter(Node::is_element)
            .map(|cell| {
                let mut text = String::new();
                odt_blocks(cell, depth + 1, &mut text);
                text
            })
            .collect();
        return push_row(cells, out);
    }
    for child in node.children().filter(Node::is_element) {
        odt_blocks(child, depth + 1, out);
    }
}

fn odt_inline(node: Node, depth: usize, out: &mut String) {
    if depth > MAX_DEPTH {
        return;
    }
    for child in node.children() {
        if child.is_text() {
            out.push_str(child.text().unwrap_or_default());
            continue;
        }
        match child.tag_name().name() {
            "s" => {
                let count = child
                    .attributes()
                    .find(|a| a.name() == "c")
                    .and_then(|a| a.value().parse().ok())
                    .unwrap_or(1_usize);
                out.push_str(&" ".repeat(count.min(1000)));
            }
            "tab" => out.push('\t'),
            "line-break" => out.push('\n'),
            "annotation" => {}
            _ => odt_inline(child, depth + 1, out),
        }
    }
}

// ---------------------------------------------------------------------------
// PPTX
// ---------------------------------------------------------------------------

pub(crate) fn pptx_text(path: &Path) -> Result<String, SdsError> {
    let mut archive = open(path)?;
    let mut out = String::new();
    let mut total = 0;
    for name in slide_names(&mut archive)? {
        let xml = entry(&mut archive, &name)?;
        total += xml.len() as u64;
        if total > MAX_XML {
            return Err(SdsError::Extract("slides are too large".into()));
        }
        slide_blocks(parse(&xml, &name)?.root_element(), 0, &mut out);
    }
    Ok(out)
}

/// Slide entries in presentation order.
fn slide_names<R: Read + Seek>(archive: &mut ZipArchive<R>) -> Result<Vec<String>, SdsError> {
    let rels_name = "ppt/_rels/presentation.xml.rels";
    let rels_xml = entry(archive, rels_name)?;
    let rels = parse(&rels_xml, rels_name)?;
    let xml = entry(archive, "ppt/presentation.xml")?;
    let presentation = parse(&xml, "ppt/presentation.xml")?;
    let target = |id: &str| {
        let relation = rels.descendants().find(|n| n.attribute("Id") == Some(id))?;
        let target = relation.attribute("Target")?;
        Some(match target.strip_prefix('/') {
            Some(absolute) => absolute.to_string(),
            None => format!("ppt/{target}"),
        })
    };
    Ok(presentation
        .descendants()
        .filter(|n| n.tag_name().name() == "sldId")
        .filter_map(|n| {
            let id = n
                .attributes()
                .find(|a| a.name() == "id" && a.namespace().is_some())?;
            target(id.value())
        })
        .collect())
}

fn slide_blocks(node: Node, depth: usize, out: &mut String) {
    if depth > MAX_DEPTH || node.tag_name().name() == "Fallback" {
        return;
    }
    match name_in(node, "drawingml") {
        Some("p") => {
            let before = out.len();
            slide_inline(node, depth, out);
            if out.len() > before {
                out.push('\n');
            }
        }
        Some("tr") => {
            let cells = node
                .children()
                .filter(|n| n.tag_name().name() == "tc")
                .map(|cell| {
                    let mut text = String::new();
                    slide_blocks(cell, depth + 1, &mut text);
                    text
                })
                .collect();
            push_row(cells, out);
        }
        _ => {
            for child in node.children().filter(Node::is_element) {
                slide_blocks(child, depth + 1, out);
            }
        }
    }
}

fn slide_inline(node: Node, depth: usize, out: &mut String) {
    if depth > MAX_DEPTH {
        return;
    }
    for child in node.children().filter(Node::is_element) {
        match name_in(child, "drawingml") {
            Some("t") => out.push_str(child.text().unwrap_or_default()),
            Some("br") => out.push('\n'),
            Some("tab") => out.push('\t'),
            Some("pPr" | "rPr" | "endParaRPr") => {}
            _ => slide_inline(child, depth + 1, out),
        }
    }
}
