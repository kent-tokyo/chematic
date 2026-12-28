use std::path::Path;

use serde_json::Value;

use super::docx_write::{Docx, Paragraph, Run, Table, TableCell, TableRow};
use crate::error::SdsError;
use crate::language::Language;
use crate::schema::SdsRoot;

mod labels;
pub(crate) use labels::{translate_key, TRANSPARENT_KEYS};

// JIS Z 7253 section names in 4 languages.
// Order: (Japanese, English, ChineseSimplified, ChineseTraditional)
//
// Sources:
//   EN   — GHS Rev.10 (UN) / ISO 11014:2020 / OSHA HazCom 2012
//   zhCN — GB/T 16483-2012 (中国国家标准)
//   zhTW — CNS 15030 (台灣 GHS 標準)
pub(crate) const SECTION_NAMES: &[(&str, &str, &str, &str)] = &[
    (
        "化学品及び会社情報",
        "Identification",
        "化学品及其企业标识",
        "化學品與廠商資料",
    ),
    (
        "危険有害性の要約",
        "Hazard(s) Identification",
        "危险性概述",
        "危害辨識資料",
    ),
    (
        "組成及び成分情報",
        "Composition / Information on Ingredients",
        "成分/组成信息",
        "成分辨識資料",
    ),
    ("応急措置", "First-Aid Measures", "急救措施", "急救措置"),
    (
        "火災時の措置",
        "Fire-Fighting Measures",
        "消防措施",
        "滅火措施",
    ),
    (
        "漏出時の措置",
        "Accidental Release Measures",
        "泄漏应急处理",
        "洩漏處理方法",
    ),
    (
        "取扱い及び保管上の注意",
        "Handling and Storage",
        "操作处置与储存",
        "安全處置與儲存方法",
    ),
    (
        "ばく露防止及び保護措置",
        "Exposure Controls / Personal Protection",
        "接触控制/个体防护",
        "暴露預防措施",
    ),
    (
        "物理的及び化学的性質",
        "Physical and Chemical Properties",
        "理化特性",
        "物理及化學性質",
    ),
    (
        "安定性及び反応性",
        "Stability and Reactivity",
        "稳定性和反应性",
        "安定性及反應性",
    ),
    (
        "有害性情報",
        "Toxicological Information",
        "毒理学信息",
        "毒性資料",
    ),
    (
        "環境影響情報",
        "Ecological Information",
        "生态学信息",
        "生態資料",
    ),
    (
        "廃棄上の注意",
        "Disposal Considerations",
        "废弃处置",
        "廢棄處置方法",
    ),
    (
        "輸送上の注意",
        "Transport Information",
        "运输信息",
        "運送資料",
    ),
    ("適用法令", "Regulatory Information", "法规信息", "法規資料"),
    ("その他の情報", "Other Information", "其他信息", "其他資料"),
];

// Mapping: SdsRoot JSON key → section index (0-based matching SECTION_NAMES)
pub(crate) const SECTION_KEYS: &[&str] = &[
    "Identification",
    "HazardIdentification",
    "Composition",
    "FirstAidMeasures",
    "FireFightingMeasures",
    "AccidentalReleaseMeasures",
    "HandlingAndStorage",
    "ExposureControlPersonalProtection",
    "PhysicalChemicalProperties",
    "StabilityReactivity",
    "ToxicologicalInformation",
    "EcologicalInformation",
    "DisposalConsiderations",
    "TransportInformation",
    "RegulatoryInformation",
    "OtherInformation",
];

pub(crate) const DOCUMENT_TITLE: &[&str] = &[
    "安全データシート",  // Japanese (JIS Z 7253)
    "Safety Data Sheet", // English (GHS/ISO 11014)
    "安全技术说明书",    // ChineseSimplified (GB/T 16483)
    "安全資料表",        // ChineseTraditional (CNS 15030)
];

pub(crate) fn lang_index(lang: Language) -> usize {
    match lang {
        Language::Japanese => 0,
        Language::English => 1,
        Language::ChineseSimplified => 2,
        Language::ChineseTraditional => 3,
    }
}

pub(crate) fn section_name(section_idx: usize, lang: Language) -> &'static str {
    let row = &SECTION_NAMES[section_idx];
    match lang {
        Language::Japanese => row.0,
        Language::English => row.1,
        Language::ChineseSimplified => row.2,
        Language::ChineseTraditional => row.3,
    }
}

// ---------------------------------------------------------------------------
// DOCX generation
// ---------------------------------------------------------------------------

// Verify the parallel arrays are in sync at compile time.
const _: () = assert!(
    SECTION_NAMES.len() == SECTION_KEYS.len(),
    "SECTION_NAMES and SECTION_KEYS must have the same length"
);

/// Renamed to [`render_docx`]; kept as a thin compat wrapper during the deprecation window.
#[deprecated(
    note = "renamed to render_docx — \"generate\" is now reserved for the CAS/composition SDS-authoring feature"
)]
pub fn generate_docx(sds: &SdsRoot, output_path: &Path, lang: Language) -> Result<(), SdsError> {
    render_docx(sds, output_path, lang)
}

/// Generates a JIS Z 7253-compliant 16-section .docx file from SDS data.
pub fn render_docx(sds: &SdsRoot, output_path: &Path, lang: Language) -> Result<(), SdsError> {
    let title = DOCUMENT_TITLE[lang_index(lang)];
    let root_val =
        serde_json::to_value(sds).map_err(|e| SdsError::Docx(format!("serialize error: {e}")))?;

    let mut doc = Docx::new();
    doc = doc.add_paragraph(Paragraph::new().add_run(Run::new().add_text(title).bold().size(32)));

    // Datasheet metadata block (date, version — not a numbered section)
    if let Some(ds) = root_val.get("Datasheet") {
        doc = render_object_fields(doc, ds, 0, lang);
    }

    // 16 numbered sections
    for (i, key) in SECTION_KEYS.iter().enumerate() {
        let heading = format!("{}. {}", i + 1, section_name(i, lang));
        doc = doc
            .add_paragraph(Paragraph::new().add_run(Run::new().add_text(heading).bold().size(24)));

        if let Some(val) = root_val.get(*key) {
            match i {
                1 => doc = render_section2_hp_table(doc, val, lang), // Section 2 H/P codes
                2 => doc = render_section3_composition_table(doc, val, lang), // Section 3 Composition
                8 => doc = render_section9_properties_table(doc, val, lang), // Section 9 Physical props
                _ => doc = render_value(doc, val, 0, lang),
            }
        }
    }

    let file = std::fs::File::create(output_path)?;
    doc.pack(file)
        .map_err(|e| SdsError::Docx(format!("pack failed: {e:?}")))?;

    Ok(())
}

// ---------------------------------------------------------------------------
// Recursive JSON-value renderer
// ---------------------------------------------------------------------------

fn render_value(doc: Docx, val: &Value, indent: usize, lang: Language) -> Docx {
    match val {
        Value::Object(_) => render_object_fields(doc, val, indent, lang),
        Value::Array(items) => {
            let mut d = doc;
            // Pure scalar arrays → join as one text block (e.g. FullText: ["line1","line2"])
            let all_scalars = items
                .iter()
                .all(|v| !matches!(v, Value::Object(_) | Value::Array(_)));
            if all_scalars {
                let text = items
                    .iter()
                    .map(value_to_text)
                    .filter(|s| !s.is_empty())
                    .collect::<Vec<_>>()
                    .join("\n");
                d = add_leaf_multiline(d, &text, indent);
            } else {
                for (i, item) in items.iter().enumerate() {
                    if matches!(item, Value::Object(_)) {
                        if items.len() > 1 {
                            d = d.add_paragraph(
                                Paragraph::new()
                                    .indent(indent_twips(indent))
                                    .add_run(Run::new().add_text(format!("[{}]", i + 1)).bold()),
                            );
                        }
                        d = render_value(d, item, indent + 1, lang);
                    } else {
                        d = add_leaf_multiline(d, &value_to_text(item), indent);
                    }
                }
            }
            d
        }
        _ => add_leaf_multiline(doc, &value_to_text(val), indent),
    }
}

fn render_object_fields(doc: Docx, val: &Value, indent: usize, lang: Language) -> Docx {
    let Value::Object(map) = val else { return doc };
    let mut d = doc;
    for (key, child) in map {
        // FullText: render content as plain paragraphs, no label
        if key == "FullText" {
            let text = value_to_text(child);
            if !text.is_empty() {
                d = add_leaf_multiline(d, &text, indent);
            }
            continue;
        }

        // AdditionalInfo: render FullText content as plain paragraphs, no label
        if key == "AdditionalInfo" {
            if let Some(full_text) = child.get("FullText") {
                let text = value_to_text(full_text);
                if !text.is_empty() {
                    d = add_leaf_multiline(d, &text, indent);
                }
            }
            continue;
        }

        // Transparent wrapper keys: render children directly without a label
        if TRANSPARENT_KEYS.iter().any(|&k| k == key.as_str()) {
            d = render_value(d, child, indent, lang);
            continue;
        }

        match child {
            Value::Object(_) => {
                let label = translate_key(key, lang);
                d = add_label(d, &label, indent);
                d = render_value(d, child, indent + 1, lang);
            }
            Value::Array(items) if items.is_empty() => {}
            Value::Array(_) => {
                let label = translate_key(key, lang);
                d = add_label(d, &label, indent);
                d = render_value(d, child, indent + 1, lang);
            }
            Value::Null => {}
            leaf => {
                let label = translate_key(key, lang);
                let text = value_to_text(leaf);
                d = add_label_value_multiline(d, &label, &text, indent);
            }
        }
    }
    d
}

// ---------------------------------------------------------------------------
// Text conversion
// ---------------------------------------------------------------------------

fn value_to_text(val: &Value) -> String {
    match val {
        Value::String(s) => s.clone(),
        Value::Number(n) => n.to_string(),
        Value::Bool(b) => b.to_string(),
        Value::Null => String::new(),
        // Arrays are joined with newlines so FullText arrays render as readable text
        Value::Array(items) => items
            .iter()
            .map(value_to_text)
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>()
            .join("\n"),
        other => serde_json::to_string(other).unwrap_or_default(),
    }
}

// ---------------------------------------------------------------------------
// Paragraph builders
// ---------------------------------------------------------------------------

fn indent_twips(indent: usize) -> i32 {
    (indent as i32) * 360 // 360 twips ≈ 0.25 inch per level
}

fn add_label(doc: Docx, label: &str, indent: usize) -> Docx {
    doc.add_paragraph(
        Paragraph::new()
            .indent(indent_twips(indent))
            .add_run(Run::new().add_text(label).bold()),
    )
}

/// Render multi-line text as separate paragraphs (split on `\n`).
fn add_leaf_multiline(doc: Docx, text: &str, indent: usize) -> Docx {
    let mut d = doc;
    for line in text.split('\n') {
        let line = line.trim_end_matches('\r').trim();
        if !line.is_empty() {
            d = d.add_paragraph(
                Paragraph::new()
                    .indent(indent_twips(indent))
                    .add_run(Run::new().add_text(line)),
            );
        }
    }
    d
}

/// Render `label: value` on one paragraph; continuation lines are indented one extra level.
fn add_label_value_multiline(doc: Docx, label: &str, value: &str, indent: usize) -> Docx {
    if value.is_empty() {
        return doc;
    }
    let lines: Vec<&str> = value
        .split('\n')
        .map(|l| l.trim_end_matches('\r').trim())
        .filter(|l| !l.is_empty())
        .collect();
    if lines.is_empty() {
        return doc;
    }
    // First line: bold label + value on the same paragraph
    let mut d = doc.add_paragraph(
        Paragraph::new()
            .indent(indent_twips(indent))
            .add_run(Run::new().add_text(format!("{label}: ")).bold())
            .add_run(Run::new().add_text(lines[0])),
    );
    // Remaining lines: continuation paragraphs with one extra indent level
    for line in &lines[1..] {
        d = d.add_paragraph(
            Paragraph::new()
                .indent(indent_twips(indent + 1))
                .add_run(Run::new().add_text(*line)),
        );
    }
    d
}

// ---------------------------------------------------------------------------
// Table helpers
// ---------------------------------------------------------------------------

/// Page usable width in twips (A4 with 2.5 cm margins ≈ 8505 twips).
const PAGE_WIDTH: usize = 8505;

fn cell_text(text: &str, width: usize) -> TableCell {
    TableCell::new(width, Paragraph::new().add_run(Run::new().add_text(text)))
}

fn cell_bold(text: &str, width: usize) -> TableCell {
    let paragraph = Paragraph::new().add_run(Run::new().add_text(text).bold());
    TableCell::new(width, paragraph).fill("D9D9D9")
}

// ---------------------------------------------------------------------------
// Section 2: H/P code 2-column tables
// ---------------------------------------------------------------------------

fn render_section2_hp_table(doc: Docx, val: &Value, lang: Language) -> Docx {
    let mut d = doc;

    // Render Classification and other top-level fields as normal
    if let Value::Object(map) = val {
        for (key, child) in map {
            if key == "HazardLabelling" {
                d = render_hazard_labelling_tables(d, child, lang);
            } else {
                {
                    let mut m = serde_json::Map::new();
                    m.insert(key.clone(), child.clone());
                    d = render_value(d, &Value::Object(m), 0, lang);
                }
            }
        }
    }
    d
}

fn render_hazard_labelling_tables(doc: Docx, val: &Value, lang: Language) -> Docx {
    let mut d = doc;

    // Signal word and pictograms as plain text
    for key in &["SignalWord", "HazardPictogram"] {
        if let Some(v) = val.get(key) {
            let label = translate_key(key, lang);
            d = add_label_value_multiline(d, &label, &value_to_text(v), 0);
        }
    }

    let (col_code, col_desc) = match lang {
        Language::Japanese => ("コード", "説明"),
        Language::English => ("Code", "Description"),
        Language::ChineseSimplified => ("代码", "说明"),
        Language::ChineseTraditional => ("代碼", "說明"),
    };

    // H-code table
    if let Some(stmts) = val.get("HazardStatement").and_then(|v| v.as_array()) {
        let h_label = translate_key("HazardStatement", lang);
        d = add_label(d, &h_label, 0);
        let w_code = 1200usize;
        let w_desc = PAGE_WIDTH - w_code;
        let header = TableRow::new(vec![
            cell_bold(col_code, w_code),
            cell_bold(col_desc, w_desc),
        ]);
        let rows: Vec<TableRow> = std::iter::once(header)
            .chain(stmts.iter().map(|s| {
                let code = s
                    .get("HazardStatementCode")
                    .map(value_to_text)
                    .unwrap_or_default();
                let desc = s.get("FullText").map(value_to_text).unwrap_or_default();
                TableRow::new(vec![cell_text(&code, w_code), cell_text(&desc, w_desc)])
            }))
            .collect();
        d = d.add_table(Table::new(rows));
    }

    // P-code tables by category
    if let Some(ps) = val.get("PrecautionaryStatements") {
        let p_label = translate_key("PrecautionaryStatements", lang);
        d = add_label(d, &p_label, 0);
        let w_code = 1200usize;
        let w_desc = PAGE_WIDTH - w_code;
        for cat in &["Prevention", "Response", "Storage", "Disposal"] {
            if let Some(stmts) = ps.get(cat).and_then(|v| v.as_array()) {
                if stmts.is_empty() {
                    continue;
                }
                let cat_label = translate_key(cat, lang);
                d = add_label(d, &cat_label, 1);
                let header = TableRow::new(vec![
                    cell_bold(col_code, w_code),
                    cell_bold(col_desc, w_desc),
                ]);
                let rows: Vec<TableRow> = std::iter::once(header)
                    .chain(stmts.iter().map(|s| {
                        let code = s
                            .get("PrecautionaryStatementCode")
                            .map(value_to_text)
                            .unwrap_or_default();
                        let desc = s.get("FullText").map(value_to_text).unwrap_or_default();
                        TableRow::new(vec![cell_text(&code, w_code), cell_text(&desc, w_desc)])
                    }))
                    .collect();
                d = d.add_table(Table::new(rows));
            }
        }
    }

    // AdditionalInfo
    if let Some(ai) = val.get("AdditionalInfo").and_then(|v| v.get("FullText")) {
        let text = value_to_text(ai);
        if !text.is_empty() {
            d = add_leaf_multiline(d, &text, 0);
        }
    }
    d
}

// ---------------------------------------------------------------------------
// Section 3: Composition 4-column table
// ---------------------------------------------------------------------------

fn render_section3_composition_table(doc: Docx, val: &Value, lang: Language) -> Docx {
    let mut d = doc;

    // CompositionType and other metadata as plain text
    if let Value::Object(map) = val {
        for (key, child) in map {
            if key == "CompositionAndConcentration" {
                d = render_composition_table(d, child, lang);
            } else {
                let label = translate_key(key, lang);
                d = add_label_value_multiline(d, &label, &value_to_text(child), 0);
            }
        }
    }
    d
}

fn render_composition_table(doc: Docx, val: &Value, lang: Language) -> Docx {
    let items = match val.as_array() {
        Some(a) if !a.is_empty() => a,
        _ => return render_value(doc, val, 0, lang),
    };

    let (h_name, h_cas, h_conc, h_note) = match lang {
        Language::Japanese => ("成分名", "CAS番号", "濃度", "備考"),
        Language::English => ("Substance Name", "CAS No.", "Concentration", "Note"),
        Language::ChineseSimplified => ("成分名", "CAS号", "浓度", "备注"),
        Language::ChineseTraditional => ("成分名", "CAS號", "濃度", "備註"),
    };

    let w = [3000usize, 1800, 1200, PAGE_WIDTH - 3000 - 1800 - 1200];
    let header = TableRow::new(vec![
        cell_bold(h_name, w[0]),
        cell_bold(h_cas, w[1]),
        cell_bold(h_conc, w[2]),
        cell_bold(h_note, w[3]),
    ]);

    let mut rows = vec![header];
    for item in items {
        let ids = item.get("SubstanceIdentifiers");

        // Substance name: IupacName or GenericName or CommonName
        let name = ids
            .and_then(|i| i.get("SubstanceNames"))
            .and_then(|n| n.get("IupacName").or_else(|| n.get("GenericName")))
            .map(value_to_text)
            .or_else(|| {
                ids.and_then(|i| i.get("CommonName"))
                    .and_then(|c| c.get("OtherName"))
                    .and_then(|a| a.as_array())
                    .and_then(|a| a.first())
                    .map(value_to_text)
            })
            .unwrap_or_default();

        // CAS number
        let cas = ids
            .and_then(|i| i.get("SubstanceIdentity"))
            .and_then(|si| si.get("CASno"))
            .and_then(|c| c.get("FullText"))
            .map(value_to_text)
            .unwrap_or_default();

        // Concentration
        let conc = item
            .get("Concentration")
            .map(|c| {
                if let Some(nr) = c.get("NumericRangeWithUnitAndQualifier") {
                    let unit = nr.get("Unit").map(value_to_text).unwrap_or_default();
                    let val = nr
                        .get("ExactValue")
                        .and_then(|v| v.get("Value"))
                        .map(value_to_text)
                        .or_else(|| {
                            let lo = nr
                                .get("LowerValue")
                                .and_then(|v| v.get("Value"))
                                .map(value_to_text)
                                .unwrap_or_default();
                            let hi = nr
                                .get("UpperValue")
                                .and_then(|v| v.get("Value"))
                                .map(value_to_text)
                                .unwrap_or_default();
                            if lo.is_empty() && hi.is_empty() {
                                None
                            } else {
                                Some(format!("{lo}–{hi}"))
                            }
                        })
                        .unwrap_or_default();
                    format!("{val} {unit}").trim().to_string()
                } else {
                    value_to_text(c)
                }
            })
            .unwrap_or_default();

        // Note / AdditionalInfo
        let note = item
            .get("AdditionalInfo")
            .and_then(|ai| ai.get("FullText"))
            .map(value_to_text)
            .unwrap_or_default();

        rows.push(TableRow::new(vec![
            cell_text(&name, w[0]),
            cell_text(&cas, w[1]),
            cell_text(&conc, w[2]),
            cell_text(&note, w[3]),
        ]));
    }

    doc.add_table(Table::new(rows))
}

// ---------------------------------------------------------------------------
// Section 9: Physical/Chemical properties 2-column table
// ---------------------------------------------------------------------------

fn render_section9_properties_table(doc: Docx, val: &Value, lang: Language) -> Docx {
    let mut d = doc;
    if let Value::Object(map) = val {
        for (key, child) in map {
            if key == "BasePhysicalChemicalProperties" {
                d = render_properties_table(d, child, lang);
            } else {
                {
                    let mut m = serde_json::Map::new();
                    m.insert(key.clone(), child.clone());
                    d = render_value(d, &Value::Object(m), 0, lang);
                }
            }
        }
    }
    d
}

fn render_properties_table(doc: Docx, val: &Value, lang: Language) -> Docx {
    let Value::Object(map) = val else {
        return render_value(doc, val, 0, lang);
    };
    if map.is_empty() {
        return doc;
    }

    let (col_prop, col_val) = match lang {
        Language::Japanese => ("項目", "値"),
        Language::English => ("Property", "Value"),
        Language::ChineseSimplified => ("项目", "值"),
        Language::ChineseTraditional => ("項目", "值"),
    };

    let w_prop = 3000usize;
    let w_val = PAGE_WIDTH - w_prop;

    let header = TableRow::new(vec![cell_bold(col_prop, w_prop), cell_bold(col_val, w_val)]);
    let mut rows = vec![header];

    for (key, child) in map {
        let label = translate_key(key, lang);
        let text = extract_property_text(child);
        if text.is_empty() {
            continue;
        }
        rows.push(TableRow::new(vec![
            cell_text(&label, w_prop),
            cell_text(&text, w_val),
        ]));
    }

    if rows.len() == 1 {
        return doc;
    } // only header, no data
    doc.add_table(Table::new(rows))
}

/// Extract a readable text value from a physical property node.
/// Handles NumericRangeWithUnitAndQualifier, AdditionalInfo, and plain strings.
fn extract_property_text(val: &Value) -> String {
    match val {
        Value::Object(map) => {
            // NumericRangeWithUnitAndQualifier
            if let Some(nr) = map.get("NumericRangeWithUnitAndQualifier") {
                let unit = nr.get("Unit").map(value_to_text).unwrap_or_default();
                let num = nr
                    .get("ExactValue")
                    .and_then(|v| v.get("Value"))
                    .map(value_to_text)
                    .or_else(|| {
                        let lo = nr
                            .get("LowerValue")
                            .and_then(|v| v.get("Value"))
                            .map(value_to_text)
                            .unwrap_or_default();
                        let hi = nr
                            .get("UpperValue")
                            .and_then(|v| v.get("Value"))
                            .map(value_to_text)
                            .unwrap_or_default();
                        if lo.is_empty() && hi.is_empty() {
                            None
                        } else {
                            Some(format!("{lo}–{hi}"))
                        }
                    })
                    .unwrap_or_default();
                let qual = nr.get("Qualifier").map(value_to_text).unwrap_or_default();
                let text = format!("{qual} {num} {unit}").trim().to_string();
                if !text.is_empty() {
                    return text;
                }
            }
            // AdditionalInfo.FullText
            if let Some(ai) = map.get("AdditionalInfo").and_then(|a| a.get("FullText")) {
                return value_to_text(ai);
            }
            // FullText directly
            if let Some(ft) = map.get("FullText") {
                return value_to_text(ft);
            }
            // Fallback: collect all scalar values
            map.values()
                .map(value_to_text)
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join("; ")
        }
        _ => value_to_text(val),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `generate` is reserved for the future CAS/composition SDS-authoring
    /// workflow; the deprecated re-export here must still only ever mean
    /// "render an existing SdsRoot", never build one from scratch.
    #[test]
    #[allow(deprecated)]
    fn deprecated_generate_docx_delegates_to_render_docx() {
        let sds = SdsRoot::default();
        let dir = tempfile::tempdir().unwrap();
        let via_deprecated = dir.path().join("via_generate_docx.docx");
        let via_render = dir.path().join("via_render_docx.docx");

        generate_docx(&sds, &via_deprecated, Language::Japanese).unwrap();
        render_docx(&sds, &via_render, Language::Japanese).unwrap();

        assert!(via_deprecated.metadata().unwrap().len() > 0);
        assert!(via_render.metadata().unwrap().len() > 0);
    }
}
