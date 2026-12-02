//! Loss-preserving CDXML document envelope.
//!
//! The molecule-only parser intentionally ignores presentation objects. This
//! API keeps the original XML as the source of truth while exposing page and
//! object boundaries for editors that need to inspect or edit document state.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::cdxml::{CdxmlError, CdxmlParseLimits};
use crate::cml::parse_xml_attrs;

pub type CdxmlValue = Value;

/// Known CDXML document/presentation object classes.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum CdxmlObjectKind {
    Atom,
    Bond,
    Fragment,
    Group,
    Arrow,
    Text,
    Caption,
    Graphic,
    Curve,
    Table,
    Scheme,
    BracketAttachment,
    Unsupported(String),
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxmlObject {
    pub tag: String,
    pub attributes: BTreeMap<String, CdxmlValue>,
    pub raw_xml: String,
    /// Parent-to-child sibling path. A page-level object has a one-element
    /// path; nested objects retain their full structural address.
    pub path: Vec<usize>,
}

/// A 2D affine transform in CDXML's `a b c d e f` order.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CdxmlTransform {
    pub matrix: [f64; 6],
}

/// Common typed text/presentation attributes used by CDXML text objects.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CdxmlTextStyle {
    pub font: Option<String>,
    pub size: Option<f64>,
    pub alignment: Option<String>,
}

impl CdxmlObject {
    /// Classify an object without discarding unsupported XML.
    pub fn kind(&self) -> CdxmlObjectKind {
        match self.tag.as_str() {
            "n" => CdxmlObjectKind::Atom,
            "b" => CdxmlObjectKind::Bond,
            "fragment" => CdxmlObjectKind::Fragment,
            "group" => CdxmlObjectKind::Group,
            "arrow" => CdxmlObjectKind::Arrow,
            "text" => CdxmlObjectKind::Text,
            "caption" => CdxmlObjectKind::Caption,
            "graphic" => CdxmlObjectKind::Graphic,
            "curve" => CdxmlObjectKind::Curve,
            "table" => CdxmlObjectKind::Table,
            "scheme" => CdxmlObjectKind::Scheme,
            "bracket_attachment" => CdxmlObjectKind::BracketAttachment,
            tag => CdxmlObjectKind::Unsupported(tag.to_owned()),
        }
    }

    /// Read common text/caption presentation attributes. The method is
    /// intentionally available for any object so extensions can opt in, while
    /// non-text objects simply return `None` when no style attributes exist.
    pub fn text_style(&self) -> Result<Option<CdxmlTextStyle>, CdxmlError> {
        let font = self
            .attributes
            .get("Font")
            .and_then(Value::as_str)
            .map(str::to_owned);
        let size = self
            .attributes
            .get("Size")
            .map(|value| parse_finite_attribute(value, "Size"))
            .transpose()?;
        let alignment = self
            .attributes
            .get("Justification")
            .or_else(|| self.attributes.get("Alignment"))
            .and_then(Value::as_str)
            .map(str::to_owned);
        if font.is_none() && size.is_none() && alignment.is_none() {
            Ok(None)
        } else {
            Ok(Some(CdxmlTextStyle {
                font,
                size,
                alignment,
            }))
        }
    }

    /// Read the optional CDXML `Matrix` attribute without guessing malformed
    /// values. The translation components are in the final two positions.
    pub fn transform(&self) -> Result<Option<CdxmlTransform>, CdxmlError> {
        let Some(value) = self.attributes.get("Matrix") else {
            return Ok(None);
        };
        let text = value
            .as_str()
            .ok_or_else(|| CdxmlError::InvalidCoords("CDXML Matrix must be a string".into()))?;
        let values = text
            .split(|c: char| c.is_ascii_whitespace() || c == ',')
            .filter(|part| !part.is_empty())
            .map(|part| {
                part.parse::<f64>().map_err(|_| {
                    CdxmlError::InvalidCoords(format!("invalid CDXML Matrix component: {part}"))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let matrix: [f64; 6] = values.try_into().map_err(|values: Vec<f64>| {
            CdxmlError::InvalidCoords(format!(
                "CDXML Matrix must contain 6 components, got {}",
                values.len()
            ))
        })?;
        if matrix.iter().any(|value| !value.is_finite()) {
            return Err(CdxmlError::InvalidCoords(
                "CDXML Matrix components must be finite".into(),
            ));
        }
        Ok(Some(CdxmlTransform { matrix }))
    }

    /// Read the optional integer z-order used by presentation objects.
    pub fn z_order(&self) -> Result<Option<i64>, CdxmlError> {
        let Some(value) = self.attributes.get("ZOrder") else {
            return Ok(None);
        };
        let text = value
            .as_str()
            .ok_or_else(|| CdxmlError::InvalidCoords("CDXML ZOrder must be a string".into()))?;
        text.parse::<i64>()
            .map(Some)
            .map_err(|_| CdxmlError::InvalidCoords(format!("invalid CDXML ZOrder value: {text}")))
    }
}

fn parse_finite_attribute(value: &CdxmlValue, name: &str) -> Result<f64, CdxmlError> {
    let text = value
        .as_str()
        .ok_or_else(|| CdxmlError::InvalidCoords(format!("CDXML {name} must be a string")))?;
    let parsed = text
        .parse::<f64>()
        .map_err(|_| CdxmlError::InvalidCoords(format!("invalid CDXML {name} value: {text}")))?;
    if !parsed.is_finite() {
        return Err(CdxmlError::InvalidCoords(format!(
            "CDXML {name} must be finite"
        )));
    }
    Ok(parsed)
}

fn parse_finite_list_attribute(value: &CdxmlValue, name: &str) -> Result<Vec<f64>, CdxmlError> {
    let text = value
        .as_str()
        .ok_or_else(|| CdxmlError::InvalidCoords(format!("CDXML {name} must be a string")))?;
    text.split(|c: char| c.is_ascii_whitespace() || c == ',')
        .filter(|part| !part.is_empty())
        .map(|part| {
            let parsed = part.parse::<f64>().map_err(|_| {
                CdxmlError::InvalidCoords(format!("invalid CDXML {name} component: {part}"))
            })?;
            if !parsed.is_finite() {
                return Err(CdxmlError::InvalidCoords(format!(
                    "CDXML {name} components must be finite"
                )));
            }
            Ok(parsed)
        })
        .collect()
}

/// A non-fatal presentation diagnostic. Unknown objects remain available via
/// `raw_xml`; callers can use these diagnostics to decide whether their own
/// editor can safely interpret the document.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxmlDiagnostic {
    pub code: String,
    pub page_index: usize,
    pub object_index: usize,
    pub tag: String,
    pub message: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxmlPage {
    pub id: Option<String>,
    pub attributes: BTreeMap<String, CdxmlValue>,
    pub children: Vec<CdxmlObject>,
}

impl CdxmlPage {
    /// Read the optional page `BoundingBox` as `left, top, right, bottom`.
    pub fn bounding_box(&self) -> Result<Option<[f64; 4]>, CdxmlError> {
        let Some(value) = self.attributes.get("BoundingBox") else {
            return Ok(None);
        };
        let values = parse_finite_list_attribute(value, "BoundingBox")?;
        let bounding_box: [f64; 4] = values.try_into().map_err(|values: Vec<f64>| {
            CdxmlError::InvalidCoords(format!(
                "CDXML BoundingBox must contain 4 components, got {}",
                values.len()
            ))
        })?;
        Ok(Some(bounding_box))
    }

    /// Find an object by its parent-to-child sibling path.
    pub fn object_at_path(&self, path: &[usize]) -> Option<&CdxmlObject> {
        self.children.iter().find(|object| object.path == path)
    }

    /// Return the direct object children of a group/path in source order.
    /// Pass an empty path to obtain page-level objects.
    pub fn child_objects(&self, parent_path: &[usize]) -> Vec<&CdxmlObject> {
        self.children
            .iter()
            .filter(|object| {
                object.path.len() == parent_path.len() + 1 && object.path.starts_with(parent_path)
            })
            .collect()
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxmlDocument {
    pub document_attributes: BTreeMap<String, CdxmlValue>,
    pub pages: Vec<CdxmlPage>,
    #[serde(skip)]
    limits: CdxmlParseLimits,
    raw_xml: String,
}

/// Safe, source-oriented edits for document-level CDXML consumers.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum CdxmlEdit {
    SetPageAttribute {
        page_id: String,
        key: String,
        value: String,
    },
    ReplaceObject {
        page_id: String,
        object_index: usize,
        raw_xml: String,
    },
    SetObjectAttribute {
        page_id: String,
        object_index: usize,
        key: String,
        value: String,
    },
    InsertObject {
        page_id: String,
        object_index: usize,
        raw_xml: String,
    },
    RemoveObject {
        page_id: String,
        object_index: usize,
    },
    /// Replace an object at a parent-to-child sibling path. `[0, 1]` means
    /// the second child of the first page-level object.
    ReplaceObjectPath {
        page_id: String,
        path: Vec<usize>,
        raw_xml: String,
    },
}

struct CdxmlDocumentParser<'a> {
    limits: &'a CdxmlParseLimits,
    document_attributes: BTreeMap<String, Value>,
    pages: Vec<CdxmlPage>,
    current: Option<CdxmlPage>,
    open_paths: Vec<Vec<usize>>,
    sibling_counts: Vec<usize>,
    saw_root: bool,
    root_closed: bool,
}

impl<'a> CdxmlDocumentParser<'a> {
    fn new(limits: &'a CdxmlParseLimits) -> Self {
        Self {
            limits,
            document_attributes: BTreeMap::new(),
            pages: Vec::new(),
            current: None,
            open_paths: Vec::new(),
            sibling_counts: Vec::new(),
            saw_root: false,
            root_closed: false,
        }
    }

    fn open_root(&mut self, line: &str) -> Result<(), CdxmlError> {
        if self.saw_root || self.root_closed {
            return Err(CdxmlError::InvalidDocument(
                "duplicate CDXML root element".into(),
            ));
        }
        self.saw_root = true;
        let attributes = parse_xml_attrs(line);
        check_attribute_budget(&attributes, self.limits)?;
        self.document_attributes = attributes
            .into_iter()
            .map(|(key, value)| (key, Value::String(value)))
            .collect();
        Ok(())
    }

    fn close_root(&mut self) -> Result<(), CdxmlError> {
        if !self.saw_root || self.root_closed || self.current.is_some() {
            return Err(CdxmlError::InvalidDocument(
                "invalid CDXML root closing element".into(),
            ));
        }
        self.root_closed = true;
        Ok(())
    }

    fn open_page(&mut self, line: &str) -> Result<(), CdxmlError> {
        if !self.saw_root || self.root_closed {
            return Err(CdxmlError::InvalidDocument(
                "page element is outside the CDXML root".into(),
            ));
        }
        if self.current.is_some() {
            return Err(CdxmlError::InvalidDocument(
                "nested page elements are not supported".into(),
            ));
        }
        if self.pages.len() >= self.limits.max_fragments {
            return Err(CdxmlError::ResourceLimit {
                resource: "pages",
                actual: self.pages.len() + 1,
                limit: self.limits.max_fragments,
            });
        }
        let attributes = parse_xml_attrs(line);
        check_attribute_budget(&attributes, self.limits)?;
        self.current = Some(CdxmlPage {
            id: attributes.get("id").cloned(),
            attributes: attributes
                .into_iter()
                .map(|(key, value)| (key, Value::String(value)))
                .collect(),
            children: Vec::new(),
        });
        self.open_paths.clear();
        self.sibling_counts.clear();
        self.sibling_counts.push(0);
        if line.ends_with("/>") {
            self.pages
                .push(self.current.take().expect("page was just initialized"));
            self.sibling_counts.clear();
        }
        Ok(())
    }

    fn close_page(&mut self) -> Result<(), CdxmlError> {
        if !self.open_paths.is_empty() {
            return Err(CdxmlError::InvalidDocument(
                "page closed with unterminated object".into(),
            ));
        }
        let page = self.current.take().ok_or_else(|| {
            CdxmlError::InvalidDocument("page closing element has no matching page".into())
        })?;
        self.pages.push(page);
        Ok(())
    }

    fn close_object(&mut self) -> Result<(), CdxmlError> {
        if self.open_paths.pop().is_none() {
            return Err(CdxmlError::InvalidDocument(
                "object closing element has no matching object".into(),
            ));
        }
        self.sibling_counts.pop();
        Ok(())
    }

    fn push_object(&mut self, raw: &str, line: &str) -> Result<(), CdxmlError> {
        let Some(page) = self.current.as_mut() else {
            return Ok(());
        };
        let tag = line
            .trim_start_matches('<')
            .split(|character: char| {
                character.is_whitespace() || character == '>' || character == '/'
            })
            .next()
            .unwrap_or_default()
            .to_owned();
        let object_limit = self.limits.max_bonds.saturating_add(self.limits.max_atoms);
        if page.children.len() >= object_limit {
            return Err(CdxmlError::ResourceLimit {
                resource: "objects",
                actual: page.children.len() + 1,
                limit: object_limit,
            });
        }
        let attributes = parse_xml_attrs(line);
        check_attribute_budget(&attributes, self.limits)?;
        let mut path = self.open_paths.last().cloned().unwrap_or_default();
        path.push(self.sibling_counts.last().copied().unwrap_or(0));
        if let Some(count) = self.sibling_counts.last_mut() {
            *count += 1;
        }
        page.children.push(CdxmlObject {
            tag,
            attributes: attributes
                .into_iter()
                .map(|(key, value)| (key, Value::String(value)))
                .collect(),
            raw_xml: raw.into(),
            path: path.clone(),
        });
        if !line.ends_with("/>") {
            self.open_paths.push(path);
            self.sibling_counts.push(0);
        }
        Ok(())
    }

    fn process_line(&mut self, raw: &str) -> Result<(), CdxmlError> {
        let line = raw.trim();
        if is_open_tag(line, "CDXML") {
            self.open_root(line)
        } else if is_close_tag(line, "CDXML") {
            self.close_root()
        } else if is_open_tag(line, "page") {
            self.open_page(line)
        } else if is_close_tag(line, "page") {
            self.close_page()
        } else if line.starts_with("</") {
            self.close_object()
        } else if self.current.is_some()
            && line.starts_with('<')
            && !line.starts_with("</")
            && !line.starts_with("<?")
            && !line.starts_with("<!")
        {
            self.push_object(raw, line)
        } else {
            Ok(())
        }
    }

    fn finish(self, input: &str) -> Result<CdxmlDocument, CdxmlError> {
        if self.current.is_some() {
            return Err(CdxmlError::InvalidCoords("unterminated page".into()));
        }
        if !self.saw_root || !self.root_closed {
            return Err(CdxmlError::InvalidDocument(
                "missing or unterminated CDXML root element".into(),
            ));
        }
        Ok(CdxmlDocument {
            document_attributes: self.document_attributes,
            pages: self.pages,
            limits: *self.limits,
            raw_xml: input.into(),
        })
    }
}

impl CdxmlDocument {
    /// Parse a CDXML document without discarding unknown presentation data.
    pub fn parse(input: &str) -> Result<Self, CdxmlError> {
        Self::parse_with_limits(input, &CdxmlParseLimits::default())
    }

    pub fn parse_with_limits(input: &str, limits: &CdxmlParseLimits) -> Result<Self, CdxmlError> {
        if input.len() > limits.max_input_bytes {
            return Err(CdxmlError::ResourceLimit {
                resource: "input bytes",
                actual: input.len(),
                limit: limits.max_input_bytes,
            });
        }
        let mut parser = CdxmlDocumentParser::new(limits);
        for (line_number, raw) in logical_cdxml_lines(input).into_iter().enumerate() {
            if line_number >= limits.max_lines {
                return Err(CdxmlError::ResourceLimit {
                    resource: "lines",
                    actual: line_number + 1,
                    limit: limits.max_lines,
                });
            }
            if raw.len() > limits.max_line_bytes {
                return Err(CdxmlError::ResourceLimit {
                    resource: "line bytes",
                    actual: raw.len(),
                    limit: limits.max_line_bytes,
                });
            }
            parser.process_line(&raw)?;
        }
        parser.finish(input)
    }

    /// Return the exact source representation, preserving unknown tags and attributes.
    pub fn write(&self) -> String {
        self.raw_xml.clone()
    }

    /// Number of document pages, including pages containing only presentation
    /// objects or otherwise unknown CDXML content.
    pub fn page_count(&self) -> usize {
        self.pages.len()
    }

    /// Return page IDs in source order. Missing IDs remain `None` so callers
    /// cannot accidentally address a page using an invented identifier.
    pub fn page_ids(&self) -> Vec<Option<&str>> {
        self.pages.iter().map(|page| page.id.as_deref()).collect()
    }

    /// Report presentation objects outside the small typed object vocabulary.
    /// The original XML is still preserved and returned by [`Self::write`].
    pub fn diagnostics(&self) -> Vec<CdxmlDiagnostic> {
        self.pages
            .iter()
            .enumerate()
            .flat_map(|(page_index, page)| {
                page.children
                    .iter()
                    .enumerate()
                    .filter(|(_, object)| !is_known_presentation_tag(&object.tag))
                    .map(move |(object_index, object)| CdxmlDiagnostic {
                        code: "unsupported_presentation_object".into(),
                        page_index,
                        object_index,
                        tag: object.tag.clone(),
                        message: "object is preserved opaquely; typed presentation semantics are unavailable".into(),
                    })
            })
            .collect()
    }

    /// Apply a JSON-encoded document edit and return the reparsed document.
    ///
    /// This is the binding-neutral command boundary. The edit is applied to
    /// the original XML, then parsed again under the normal resource limits.
    pub fn apply_json_edit(&self, edit_json: &str) -> Result<Self, CdxmlError> {
        let edit: CdxmlEdit = serde_json::from_str(edit_json).map_err(|error| {
            CdxmlError::InvalidCoords(format!("invalid CDXML edit JSON: {error}"))
        })?;
        self.apply(&edit)
    }

    fn editable_lines(&self) -> Vec<String> {
        if needs_logical_edit_lines(&self.raw_xml) {
            logical_cdxml_lines(&self.raw_xml)
        } else {
            self.raw_xml.lines().map(str::to_owned).collect()
        }
    }

    fn validate_edit(&self, edit: &CdxmlEdit) -> Result<(), CdxmlError> {
        match edit {
            CdxmlEdit::SetPageAttribute { key, .. } | CdxmlEdit::SetObjectAttribute { key, .. } => {
                validate_attribute_name(key)?
            }
            _ => {}
        }
        match edit {
            CdxmlEdit::ReplaceObject { raw_xml, .. }
            | CdxmlEdit::InsertObject { raw_xml, .. }
            | CdxmlEdit::ReplaceObjectPath { raw_xml, .. } => {
                validate_object_fragment(raw_xml, &self.limits)?;
            }
            _ => {}
        }
        Ok(())
    }

    fn resolve_page(&self, edit: &CdxmlEdit) -> Result<usize, CdxmlError> {
        let page_id = page_id_for(edit);
        let pages = self
            .pages
            .iter()
            .enumerate()
            .filter_map(|(index, page)| (page.id.as_deref() == Some(page_id)).then_some(index))
            .collect::<Vec<_>>();
        match pages.as_slice() {
            [] => Err(CdxmlError::UnknownAtomRef("unknown page id".into())),
            [page] => Ok(*page),
            _ => Err(CdxmlError::AmbiguousPageId(page_id.into())),
        }
    }

    fn apply_path_edit(
        &self,
        mut lines: Vec<String>,
        page: usize,
        path: &[usize],
        raw_xml: &str,
    ) -> Result<Self, CdxmlError> {
        if path.is_empty() {
            return Err(CdxmlError::UnknownAtomRef("object path is empty".into()));
        }
        let mut current_page = 0;
        let mut in_target = false;
        let mut open_paths = Vec::<Vec<usize>>::new();
        let mut sibling_counts = vec![0];
        for index in 0..lines.len() {
            let line = lines[index].trim().to_owned();
            if line.starts_with("<page") && !line.starts_with("</page") {
                in_target = current_page == page;
                open_paths.clear();
                sibling_counts.clear();
                sibling_counts.push(0);
                continue;
            }
            if !in_target {
                if line.starts_with("</page") {
                    current_page += 1;
                }
                continue;
            }
            if line.starts_with("</page") {
                in_target = false;
                current_page += 1;
                continue;
            }
            if line.starts_with("</") {
                if !open_paths.is_empty() {
                    open_paths.pop();
                    sibling_counts.pop();
                }
                continue;
            }
            if !is_editable_object_line(&line) {
                continue;
            }
            let mut object_path = open_paths.last().cloned().unwrap_or_default();
            object_path.push(*sibling_counts.last().unwrap_or(&0));
            if let Some(count) = sibling_counts.last_mut() {
                *count += 1;
            }
            if object_path == path {
                lines[index] = raw_xml.into();
                return self.parse_edited_lines(lines);
            }
            if !line.ends_with("/>") {
                open_paths.push(object_path);
                sibling_counts.push(0);
            }
        }
        Err(CdxmlError::UnknownAtomRef("object path not found".into()))
    }

    fn apply_collection_edit(
        &self,
        mut lines: Vec<String>,
        page: usize,
        edit: &CdxmlEdit,
    ) -> Result<Self, CdxmlError> {
        let mut current_page = 0;
        let mut in_target = false;
        let mut seen_objects = 0;
        for index in 0..lines.len() {
            let line = lines[index].trim().to_owned();
            if line.starts_with("<page") && !line.starts_with("</page") {
                in_target = current_page == page;
                seen_objects = 0;
            } else if in_target && is_editable_object_line(&line) {
                if let CdxmlEdit::RemoveObject {
                    object_index: target,
                    ..
                } = edit
                    && seen_objects == *target
                {
                    lines.remove(index);
                    return self.parse_edited_lines(lines);
                }
                seen_objects += 1;
            } else if line.starts_with("</page") {
                if in_target
                    && let CdxmlEdit::InsertObject {
                        object_index: target,
                        raw_xml,
                        ..
                    } = edit
                    && seen_objects == *target
                {
                    lines.insert(index, raw_xml.clone());
                    return self.parse_edited_lines(lines);
                }
                current_page += 1;
                in_target = false;
            }
        }
        Err(CdxmlError::UnknownAtomRef(
            "object index out of range".into(),
        ))
    }

    fn set_attribute(line: &str, key: &str, value: &str, page: bool) -> String {
        let mut attributes = parse_xml_attrs(line);
        attributes.insert(key.into(), value.into());
        let tag = if page {
            "page"
        } else {
            line.trim_start_matches('<')
                .split(|character: char| {
                    character.is_whitespace() || character == '>' || character == '/'
                })
                .next()
                .unwrap_or_default()
        };
        let mut rebuilt = format!("<{tag}");
        for (name, value) in attributes {
            rebuilt.push_str(&format!(" {name}=\"{}\"", xml_escape(&value)));
        }
        rebuilt.push_str(if !page && line.ends_with("/>") {
            "/>"
        } else {
            ">"
        });
        rebuilt
    }

    fn apply_indexed_edit(
        &self,
        mut lines: Vec<String>,
        page: usize,
        edit: &CdxmlEdit,
    ) -> Result<Self, CdxmlError> {
        let mut page_index = 0;
        let mut in_page = false;
        let mut object_index = 0;
        for line in &mut lines {
            let trimmed = line.trim().to_owned();
            if trimmed.starts_with("<page") && !trimmed.starts_with("</page") {
                in_page = page_index == page;
                object_index = 0;
                if in_page && let CdxmlEdit::SetPageAttribute { key, value, .. } = edit {
                    *line = Self::set_attribute(&trimmed, key, value, true);
                }
            }
            if in_page && is_editable_object_line(&trimmed) && !trimmed.starts_with("<page") {
                match edit {
                    CdxmlEdit::ReplaceObject {
                        object_index: target,
                        raw_xml,
                        ..
                    } if object_index == *target => *line = raw_xml.clone(),
                    CdxmlEdit::SetObjectAttribute {
                        object_index: target,
                        key,
                        value,
                        ..
                    } if object_index == *target => {
                        *line = Self::set_attribute(&trimmed, key, value, false);
                    }
                    _ => {}
                }
                object_index += 1;
            }
            if trimmed.starts_with("</page") {
                in_page = false;
                page_index += 1;
            }
        }
        self.parse_edited_lines(lines)
    }

    /// Apply a bounded edit and reparse, so indexes/attributes stay consistent.
    pub fn apply(&self, edit: &CdxmlEdit) -> Result<Self, CdxmlError> {
        let lines = self.editable_lines();
        self.validate_edit(edit)?;
        let page = self.resolve_page(edit)?;
        match edit {
            CdxmlEdit::ReplaceObjectPath { path, raw_xml, .. } => {
                self.apply_path_edit(lines, page, path, raw_xml)
            }
            CdxmlEdit::InsertObject { .. } | CdxmlEdit::RemoveObject { .. } => {
                self.apply_collection_edit(lines, page, edit)
            }
            _ => self.apply_indexed_edit(lines, page, edit),
        }
    }

    fn parse_edited_lines(&self, lines: Vec<String>) -> Result<Self, CdxmlError> {
        let separator = if self.raw_xml.contains("\r\n") {
            "\r\n"
        } else if !self.raw_xml.contains(['\r', '\n']) {
            ""
        } else {
            "\n"
        };
        let mut edited = lines.join(separator);
        if self.raw_xml.ends_with(['\n', '\r']) {
            edited.push_str(separator);
        }
        Self::parse_with_limits(&edited, &self.limits)
    }

    /// A JSON-safe structural summary for editor and binding layers.
    pub fn to_json(&self) -> Value {
        let pages = self
            .pages
            .iter()
            .map(|p| {
                serde_json::json!({
                    "id": p.id,
                    "attributes": p.attributes,
                    "children": p.children.iter().map(|o| serde_json::json!({
                        "tag": o.tag, "kind": o.kind(), "attributes": o.attributes, "raw_xml": o.raw_xml,
                        "path": o.path
                    })).collect::<Vec<_>>()
                })
            })
            .collect::<Vec<_>>();
        serde_json::json!({
            "schema": "chematic.cdxml-document.v1",
            "document_attributes": self.document_attributes,
            "pages": pages,
            "diagnostics": self.diagnostics(),
        })
    }
}

fn xml_escape(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('"', "&quot;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Split markup boundaries that share one physical line into parser records.
/// CDXML is XML, so a producer may legally emit a minified document. Attribute
/// values can contain `>`; those bytes must not be treated as tag boundaries.
pub(crate) fn logical_cdxml_lines(input: &str) -> Vec<String> {
    let mut records = Vec::new();
    let mut position = 0;
    while position < input.len() {
        let Some(offset) = input[position..].find('<') else {
            let tail = &input[position..];
            if !tail.trim().is_empty() {
                records.push(tail.to_string());
            }
            break;
        };
        let start = position + offset;
        let text = &input[position..start];
        if !text.trim().is_empty() {
            records.push(text.to_string());
        }
        let markup = &input[start..];
        // XML comments, CDATA and processing instructions can themselves
        // contain '>' or apparent atom tags. Keep them in one opaque record.
        let terminator = if markup.starts_with("<!--") {
            Some("-->")
        } else if markup.starts_with("<![CDATA[") {
            Some("]]>")
        } else if markup.starts_with("<?") {
            Some("?>")
        } else {
            None
        };
        let length = if let Some(terminator) = terminator {
            markup
                .find(terminator)
                .map_or(markup.len(), |i| i + terminator.len())
        } else {
            let mut quote = None;
            markup
                .char_indices()
                .find_map(|(offset, ch)| {
                    match (quote, ch) {
                        (None, '"') | (None, '\'') => quote = Some(ch),
                        (Some(q), ch) if q == ch => quote = None,
                        (None, '>') => return Some(offset + ch.len_utf8()),
                        _ => {}
                    }
                    None
                })
                .unwrap_or(markup.len())
        };
        position = start + length;
        records.push(input[start..position].to_string());
    }
    records
}

fn needs_logical_edit_lines(input: &str) -> bool {
    input
        .lines()
        .any(|line| logical_cdxml_lines(line).len() > 1)
}

fn check_attribute_budget(
    attributes: &std::collections::HashMap<String, String>,
    limits: &CdxmlParseLimits,
) -> Result<(), CdxmlError> {
    let actual = attributes
        .iter()
        .map(|(key, value)| key.len().saturating_add(value.len()))
        .fold(0usize, usize::saturating_add);
    if actual > limits.max_attribute_bytes {
        return Err(CdxmlError::ResourceLimit {
            resource: "attributes",
            actual,
            limit: limits.max_attribute_bytes,
        });
    }
    Ok(())
}

pub(crate) fn is_open_tag(line: &str, name: &str) -> bool {
    let Some(rest) = line.strip_prefix('<') else {
        return false;
    };
    let Some(tail) = rest.strip_prefix(name) else {
        return false;
    };
    tail.is_empty()
        || tail
            .chars()
            .next()
            .is_some_and(|ch| ch.is_whitespace() || ch == '>' || ch == '/')
}

pub(crate) fn is_close_tag(line: &str, name: &str) -> bool {
    let Some(rest) = line.strip_prefix("</") else {
        return false;
    };
    let Some(tail) = rest.strip_prefix(name) else {
        return false;
    };
    tail.is_empty() || tail.starts_with('>')
}

fn validate_object_fragment(raw_xml: &str, limits: &CdxmlParseLimits) -> Result<(), CdxmlError> {
    let fragment = raw_xml.trim();
    if fragment.is_empty()
        || !fragment.starts_with('<')
        || fragment.starts_with("</")
        || fragment.starts_with("<?")
        || fragment.starts_with("<!")
    {
        return Err(CdxmlError::InvalidCoords(
            "edited object must contain an element fragment".into(),
        ));
    }
    let wrapped = format!("<CDXML>\n<page id=\"__edit__\">\n{fragment}\n</page>\n</CDXML>");
    let parsed = CdxmlDocument::parse_with_limits(&wrapped, limits)?;
    if parsed.pages.len() != 1 || parsed.pages[0].children.is_empty() {
        return Err(CdxmlError::InvalidCoords(
            "edited object must contain at least one element".into(),
        ));
    }
    Ok(())
}

fn validate_attribute_name(name: &str) -> Result<(), CdxmlError> {
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return Err(CdxmlError::InvalidCoords(
            "edited attribute name must not be empty".into(),
        ));
    };
    let valid_start = first.is_ascii_alphabetic() || first == '_';
    let valid_rest =
        chars.all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | ':' | '.'));
    if !valid_start || !valid_rest {
        return Err(CdxmlError::InvalidCoords(format!(
            "invalid edited attribute name: {name:?}"
        )));
    }
    Ok(())
}

fn is_known_presentation_tag(tag: &str) -> bool {
    matches!(
        tag,
        "n" | "b"
            | "fragment"
            | "group"
            | "arrow"
            | "text"
            | "caption"
            | "graphic"
            | "curve"
            | "table"
            | "scheme"
            | "bracket_attachment"
    )
}

fn page_id_for(edit: &CdxmlEdit) -> &str {
    match edit {
        CdxmlEdit::SetPageAttribute { page_id, .. }
        | CdxmlEdit::ReplaceObject { page_id, .. }
        | CdxmlEdit::SetObjectAttribute { page_id, .. }
        | CdxmlEdit::InsertObject { page_id, .. }
        | CdxmlEdit::RemoveObject { page_id, .. }
        | CdxmlEdit::ReplaceObjectPath { page_id, .. } => page_id,
    }
}

fn is_editable_object_line(line: &str) -> bool {
    line.starts_with('<')
        && !line.starts_with("</")
        && !line.starts_with("<?")
        && !line.starts_with("<!")
        && !line.starts_with("<page")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_pages_objects_and_unknown_attributes() {
        let input = "<CDXML customRoot=\"keep\">\n<page id=\"p2\" custom=\"x\">\n<n id=\"1\" Element=\"6\" customNode=\"y\"/>\n<arrow id=\"a1\" Head3=\"yes\"/>\n</page>\n</CDXML>\n";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(doc.pages.len(), 1);
        assert_eq!(doc.pages[0].id.as_deref(), Some("p2"));
        assert_eq!(doc.pages[0].children[1].tag, "arrow");
        assert_eq!(doc.pages[0].children[1].kind(), CdxmlObjectKind::Arrow);
        assert_eq!(
            doc.pages[0].children[1].attributes["Head3"],
            Value::String("yes".into())
        );
        assert!(doc.diagnostics().is_empty());
        assert_eq!(doc.to_json()["pages"][0]["children"][1]["kind"], "Arrow");
        assert_eq!(doc.write(), input);
    }

    #[test]
    fn reports_unknown_presentation_objects_without_dropping_them() {
        let input = "<CDXML>\n<page id=\"p1\">\n<customGraphic id=\"g1\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let diagnostics = doc.diagnostics();
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(diagnostics[0].code, "unsupported_presentation_object");
        assert_eq!(diagnostics[0].page_index, 0);
        assert_eq!(diagnostics[0].object_index, 0);
        assert_eq!(diagnostics[0].tag, "customGraphic");
        assert_eq!(
            doc.pages[0].children[0].kind(),
            CdxmlObjectKind::Unsupported("customGraphic".into())
        );
        assert_eq!(
            doc.to_json()["pages"][0]["children"][0]["kind"],
            serde_json::json!({"Unsupported": "customGraphic"})
        );
        assert_eq!(doc.write(), input);
        assert_eq!(doc.to_json()["diagnostics"].as_array().unwrap().len(), 1);
    }

    #[test]
    fn reads_typed_transform_and_z_order_without_guessing() {
        let input = "<CDXML>\n<page id=\"p1\">\n<graphic Matrix=\"1 0 0 1 12.5 -3\" ZOrder=\"7\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let object = &doc.pages[0].children[0];
        assert_eq!(
            object.transform().unwrap().unwrap().matrix,
            [1.0, 0.0, 0.0, 1.0, 12.5, -3.0]
        );
        assert_eq!(object.z_order().unwrap(), Some(7));

        let malformed = CdxmlDocument::parse(
            "<CDXML>\n<page id=\"p1\">\n<graphic Matrix=\"1 0\"/>\n</page>\n</CDXML>",
        )
        .unwrap();
        assert!(matches!(
            malformed.pages[0].children[0].transform(),
            Err(CdxmlError::InvalidCoords(_))
        ));
    }

    #[test]
    fn reads_typed_text_style_and_rejects_invalid_size() {
        let input = "<CDXML>\n<page id=\"p1\">\n<text Font=\"Helvetica\" Size=\"12.5\" Justification=\"center\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(
            doc.pages[0].children[0].text_style().unwrap(),
            Some(CdxmlTextStyle {
                font: Some("Helvetica".into()),
                size: Some(12.5),
                alignment: Some("center".into()),
            })
        );

        let malformed = CdxmlDocument::parse(
            "<CDXML>\n<page id=\"p1\">\n<caption Size=\"NaN\"/>\n</page>\n</CDXML>",
        )
        .unwrap();
        assert!(matches!(
            malformed.pages[0].children[0].text_style(),
            Err(CdxmlError::InvalidCoords(_))
        ));
    }

    #[test]
    fn reads_typed_page_bounding_box_and_rejects_invalid_shape() {
        let input = "<CDXML>\n<page id=\"p1\" BoundingBox=\"0 100 200 0\">\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(
            doc.pages[0].bounding_box().unwrap(),
            Some([0.0, 100.0, 200.0, 0.0])
        );

        let malformed = CdxmlDocument::parse(
            "<CDXML>\n<page id=\"p1\" BoundingBox=\"0 100 NaN 0\">\n</page>\n</CDXML>",
        )
        .unwrap();
        assert!(matches!(
            malformed.pages[0].bounding_box(),
            Err(CdxmlError::InvalidCoords(_))
        ));
    }

    #[test]
    fn rejects_missing_or_ambiguous_document_root() {
        for input in ["garbage", "<CDXMLFoo/>", "<CDXML>"] {
            assert!(matches!(
                CdxmlDocument::parse(input),
                Err(CdxmlError::InvalidDocument(_))
            ));
        }
    }

    #[test]
    fn rejects_malformed_page_nesting() {
        for input in [
            "<CDXML>\n</page>\n</CDXML>",
            "<CDXML>\n<page id=\"p1\">\n<page id=\"p2\">\n</page>\n</page>\n</CDXML>",
        ] {
            assert!(matches!(
                CdxmlDocument::parse(input),
                Err(CdxmlError::InvalidDocument(_))
            ));
        }
    }

    #[test]
    fn accepts_empty_document_with_exact_root_name() {
        let doc = CdxmlDocument::parse("<CDXML></CDXML>").unwrap();
        assert_eq!(doc.page_count(), 0);
    }

    #[test]
    fn accepts_self_closing_empty_page() {
        let doc = CdxmlDocument::parse("<CDXML><page id=\"empty\"/></CDXML>").unwrap();
        assert_eq!(doc.page_ids(), vec![Some("empty")]);
        assert!(doc.pages[0].children.is_empty());
    }

    #[test]
    fn extracts_pages_from_minified_cdxml_without_changing_source() {
        let input = "<CDXML><page id=\"p1\"><arrow id=\"a1\"/></page></CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(doc.page_count(), 1);
        assert_eq!(doc.page_ids(), vec![Some("p1")]);
        assert_eq!(doc.pages[0].children[0].tag, "arrow");
        assert_eq!(doc.write(), input);
    }

    #[test]
    fn edits_minified_cdxml_without_expanding_its_layout() {
        let input = "<CDXML><page id=\"p1\"><arrow id=\"a1\"/></page></CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let edited = doc
            .apply(&CdxmlEdit::SetPageAttribute {
                page_id: "p1".into(),
                key: "title".into(),
                value: "Page 1".into(),
            })
            .unwrap();
        assert!(!edited.write().contains('\n'));
        assert!(edited.write().contains("title=\"Page 1\""));
        assert_eq!(edited.page_count(), 1);
    }

    #[test]
    fn rejects_page_budget() {
        let input = "<CDXML>\n<page id=\"p1\"></page>\n</CDXML>";
        let limits = CdxmlParseLimits {
            max_fragments: 0,
            ..Default::default()
        };
        assert!(matches!(
            CdxmlDocument::parse_with_limits(input, &limits),
            Err(CdxmlError::ResourceLimit {
                resource: "pages",
                ..
            })
        ));
    }

    #[test]
    fn rejects_attribute_budget() {
        let input = "<CDXML root_attr=\"1234567890\">\n<page id=\"p1\" page_attr=\"1234567890\">\n<arrow id=\"a1\" object_attr=\"1234567890\"/>\n</page>\n</CDXML>";
        let limits = CdxmlParseLimits {
            max_attribute_bytes: 8,
            ..Default::default()
        };
        assert!(matches!(
            CdxmlDocument::parse_with_limits(input, &limits),
            Err(CdxmlError::ResourceLimit {
                resource: "attributes",
                ..
            })
        ));
    }

    #[test]
    fn applies_page_and_object_edits_without_losing_unknown_data() {
        let input = "<CDXML>\n<page id=\"p1\" keep=\"yes\">\n<arrow id=\"a1\" custom=\"z\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let doc = doc
            .apply(&CdxmlEdit::SetPageAttribute {
                page_id: "p1".into(),
                key: "title".into(),
                value: "Page 1".into(),
            })
            .unwrap();
        let doc = doc
            .apply(&CdxmlEdit::ReplaceObject {
                page_id: "p1".into(),
                object_index: 0,
                raw_xml: "<text id=\"t1\" custom=\"z\"/>".into(),
            })
            .unwrap();
        let doc = doc
            .apply(&CdxmlEdit::SetObjectAttribute {
                page_id: "p1".into(),
                object_index: 0,
                key: "label".into(),
                value: "A&B".into(),
            })
            .unwrap();
        assert!(doc.write().contains("title=\"Page 1\""));
        assert!(doc.write().contains("<text"));
        assert!(doc.write().contains("custom=\"z\""));
        assert!(doc.write().contains("label=\"A&amp;B\""));

        let doc = doc
            .apply(&CdxmlEdit::InsertObject {
                page_id: "p1".into(),
                object_index: 1,
                raw_xml: "<graphic id=\"g1\"/>".into(),
            })
            .unwrap();
        assert!(doc.write().contains("<graphic id=\"g1\"/>"));
        let doc = doc
            .apply(&CdxmlEdit::RemoveObject {
                page_id: "p1".into(),
                object_index: 1,
            })
            .unwrap();
        assert!(!doc.write().contains("<graphic id=\"g1\"/>"));
    }

    #[test]
    fn rejects_non_element_object_edits() {
        let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let error = doc
            .apply(&CdxmlEdit::ReplaceObject {
                page_id: "p1".into(),
                object_index: 0,
                raw_xml: "not xml".into(),
            })
            .unwrap_err();
        assert!(matches!(error, CdxmlError::InvalidCoords(_)));
    }

    #[test]
    fn rejects_invalid_attribute_names_in_edits() {
        let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let error = doc
            .apply(&CdxmlEdit::SetObjectAttribute {
                page_id: "p1".into(),
                object_index: 0,
                key: "bad\" key".into(),
                value: "value".into(),
            })
            .unwrap_err();
        assert!(matches!(error, CdxmlError::InvalidCoords(_)));
    }

    #[test]
    fn edits_preserve_line_ending_and_trailing_newline_style() {
        let input = "<CDXML>\r\n<page id=\"p1\">\r\n<arrow id=\"a1\"/>\r\n</page>\r\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let edited = doc
            .apply(&CdxmlEdit::SetPageAttribute {
                page_id: "p1".into(),
                key: "title".into(),
                value: "Page 1".into(),
            })
            .unwrap();
        assert!(edited.write().contains("\r\n"));
        assert!(!edited.write().replace("\r\n", "").contains('\n'));
        assert!(!edited.write().ends_with('\n'));
    }

    #[test]
    fn edits_reuse_the_document_resource_limits() {
        let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
        let limits = CdxmlParseLimits {
            max_attribute_bytes: 12,
            ..Default::default()
        };
        let doc = CdxmlDocument::parse_with_limits(input, &limits).unwrap();
        let error = doc
            .apply(&CdxmlEdit::SetObjectAttribute {
                page_id: "p1".into(),
                object_index: 0,
                key: "label".into(),
                value: "this value exceeds the original limit".into(),
            })
            .unwrap_err();
        assert!(matches!(
            error,
            CdxmlError::ResourceLimit {
                resource: "attributes",
                ..
            }
        ));
    }

    #[test]
    fn edits_reject_ambiguous_page_ids() {
        let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n<page id=\"p1\">\n<arrow id=\"a2\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        let error = doc
            .apply(&CdxmlEdit::SetPageAttribute {
                page_id: "p1".into(),
                key: "title".into(),
                value: "ambiguous".into(),
            })
            .unwrap_err();
        assert!(matches!(error, CdxmlError::AmbiguousPageId(ref id) if id == "p1"));
    }

    #[test]
    fn replaces_nested_object_by_loss_preserving_path() {
        let input = "<CDXML>\n<page id=\"p1\">\n<group id=\"g1\" unknown=\"keep\">\n<arrow id=\"a1\" Custom=\"keep\"/>\n</group>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(doc.pages[0].children[0].path, vec![0]);
        assert_eq!(doc.pages[0].children[1].path, vec![0, 0]);
        assert_eq!(doc.pages[0].child_objects(&[]).len(), 1);
        assert_eq!(doc.pages[0].child_objects(&[0])[0].tag, "arrow");
        assert_eq!(doc.pages[0].object_at_path(&[0, 0]).unwrap().tag, "arrow");
        let doc = doc
            .apply(&CdxmlEdit::ReplaceObjectPath {
                page_id: "p1".into(),
                path: vec![0, 0],
                raw_xml: "<text id=\"t1\" Custom=\"keep\"/>".into(),
            })
            .unwrap();
        let output = doc.write();
        assert!(output.contains("<group id=\"g1\" unknown=\"keep\">"));
        assert!(output.contains("<text id=\"t1\" Custom=\"keep\"/>"));
        assert!(!output.contains("<arrow id=\"a1\""));
    }

    #[test]
    fn applies_json_command_across_multiple_pages() {
        let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n<page id=\"p2\">\n<text id=\"t1\"/>\n</page>\n</CDXML>";
        let doc = CdxmlDocument::parse(input).unwrap();
        assert_eq!(doc.page_count(), 2);
        assert_eq!(doc.page_ids(), vec![Some("p1"), Some("p2")]);
        let edited = doc
            .apply_json_edit(
                r#"{"kind":"set_page_attribute","page_id":"p2","key":"title","value":"Page 2"}"#,
            )
            .unwrap();
        assert!(
            edited.write().contains("title=\"Page 2\""),
            "{}",
            edited.write()
        );
        assert!(edited.write().contains("<arrow id=\"a1\"/>"));
    }
}
