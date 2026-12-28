//! Visible text of an HTML page.

use markup5ever_rcdom::{Handle, NodeData, RcDom};

/// Extract visible text from an HTML string, skipping script/style/nav elements.
/// Table cells are tab-separated; rows are newline-separated.
pub fn extract_text_from_html_str(html: &str) -> String {
    use html5ever::tendril::TendrilSink;

    let document = html5ever::parse_document(RcDom::default(), Default::default()).one(html);

    let body = match elements(&document.document, &["body"]).into_iter().next() {
        Some(b) => b,
        None => return String::new(),
    };

    let mut out = String::new();

    for node in body.children.borrow().iter() {
        collect_node_text(node, &mut out);
    }

    out
}

/// Descendant elements with one of the local names, in document order.
fn elements(node: &Handle, names: &[&str]) -> Vec<Handle> {
    let mut found = Vec::new();
    let mut stack: Vec<Handle> = node.children.borrow().iter().rev().cloned().collect();
    while let Some(next) = stack.pop() {
        if element_name(&next).is_some_and(|n| names.contains(&n)) {
            found.push(next.clone());
        }
        stack.extend(next.children.borrow().iter().rev().cloned());
    }
    found
}

fn element_name(node: &Handle) -> Option<&str> {
    match &node.data {
        NodeData::Element { name, .. } => Some(&name.local),
        _ => None,
    }
}

/// All descendant text, concatenated.
fn text_of(node: &Handle) -> String {
    let mut out = String::new();
    let mut stack: Vec<Handle> = vec![node.clone()];
    while let Some(next) = stack.pop() {
        if let NodeData::Text { contents } = &next.data {
            out.push_str(&contents.borrow());
        }
        stack.extend(next.children.borrow().iter().rev().cloned());
    }
    out
}

fn collect_node_text(el: &Handle, out: &mut String) {
    let Some(tag) = element_name(el) else { return };

    if tag == "table" {
        for row in elements(el, &["tr"]) {
            let cells: Vec<String> = elements(&row, &["td", "th"])
                .iter()
                .map(|c| text_of(c).trim().to_string())
                .filter(|s| !s.is_empty())
                .collect();
            if !cells.is_empty() {
                out.push_str(&cells.join("\t"));
                out.push('\n');
            }
        }
        return;
    }

    // Skip noise elements
    if matches!(
        tag,
        "script" | "style" | "nav" | "header" | "footer" | "noscript"
    ) {
        return;
    }

    // For block-like elements emit a newline before and after.
    let is_block = matches!(
        tag,
        "p" | "div"
            | "section"
            | "article"
            | "li"
            | "dt"
            | "dd"
            | "h1"
            | "h2"
            | "h3"
            | "h4"
            | "h5"
            | "h6"
            | "br"
            | "hr"
            | "blockquote"
            | "pre"
    );

    if is_block && !out.ends_with('\n') {
        out.push('\n');
    }

    for child in el.children.borrow().iter() {
        if let NodeData::Text { contents } = &child.data {
            let contents = contents.borrow();
            let t = contents.trim();
            if !t.is_empty() {
                out.push_str(t);
                out.push(' ');
            }
        } else {
            collect_node_text(child, out);
        }
    }

    if is_block && !out.ends_with('\n') {
        out.push('\n');
    }
}
