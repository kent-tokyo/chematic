/// HTML generation for SDS data in JIS Z 7253 16-section layout.
use crate::error::SdsError;
use crate::language::Language;
use crate::schema::SdsRoot;

use super::generator::{
    lang_index, numeric_range_text, section_name, translate_key, DOCUMENT_TITLE, SECTION_KEYS,
    TRANSPARENT_KEYS,
};

/// Renamed to [`render_html`]; kept as a thin compat wrapper during the deprecation window.
#[deprecated(
    note = "renamed to render_html — \"generate\" is now reserved for the CAS/composition SDS-authoring feature"
)]
pub fn generate_html(sds: &SdsRoot, lang: Language) -> Result<String, SdsError> {
    render_html(sds, lang)
}

/// Generate an HTML document from an [`SdsRoot`] in the given language.
///
/// The output is a self-contained UTF-8 HTML5 document with inline CSS
/// including `@media print` styles suitable for printing to PDF.
pub fn render_html(sds: &SdsRoot, lang: Language) -> Result<String, SdsError> {
    let json = serde_json::to_value(sds)
        .map_err(|e| SdsError::Extract(format!("SDS serialize error: {e}")))?;

    let lang_idx = lang_index(lang);
    let title = DOCUMENT_TITLE[lang_idx];

    let product_name = json
        .pointer("/Identification/TradeProductIdentity/TradeNameJP")
        .or_else(|| json.pointer("/Identification/TradeProductIdentity/TradeNameEN"))
        .and_then(|v| v.as_str())
        .unwrap_or(title);

    let mut html = String::with_capacity(65_536);
    html.push_str(&format!(
        r#"<!DOCTYPE html>
<html lang="{lang_attr}">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{page_title}</title>
<style>
  body {{
    font-family: "Noto Sans JP", "Hiragino Sans", "Meiryo", sans-serif;
    font-size: 10pt;
    color: #1a1a1a;
    max-width: 1000px;
    margin: 0 auto;
    padding: 1em 2em;
  }}
  h1 {{
    font-size: 16pt;
    border-bottom: 2px solid #2c5f8a;
    padding-bottom: 0.3em;
    color: #2c5f8a;
  }}
  h2 {{
    font-size: 12pt;
    background: #2c5f8a;
    color: white;
    padding: 0.2em 0.6em;
    margin-top: 1.2em;
    page-break-after: avoid;
  }}
  table {{
    border-collapse: collapse;
    width: 100%;
    margin: 0.4em 0;
    font-size: 9pt;
  }}
  th, td {{
    border: 1px solid #bbb;
    padding: 0.3em 0.5em;
    vertical-align: top;
  }}
  th {{
    background: #e8eef5;
    font-weight: bold;
    white-space: nowrap;
    width: 30%;
  }}
  .kv-key {{
    background: #f4f6f9;
    font-weight: bold;
    width: 35%;
  }}
  ul {{
    margin: 0.2em 0;
    padding-left: 1.5em;
  }}
  @media print {{
    body {{ font-size: 9pt; padding: 0; }}
    h2 {{ page-break-after: avoid; }}
    table, tr, td, th {{ page-break-inside: avoid; }}
  }}
</style>
</head>
<body>
<h1>{title} — {product_name}</h1>
"#,
        lang_attr = lang_attr(lang),
        page_title = html_escape(title),
        title = html_escape(title),
        product_name = html_escape(product_name),
    ));

    let obj = match &json {
        serde_json::Value::Object(o) => o,
        _ => return Err(SdsError::Extract("SDS JSON is not an object".into())),
    };

    for (i, key) in SECTION_KEYS.iter().enumerate() {
        let section_label = section_name(i, lang);
        html.push_str(&format!(
            "<h2>{}. {}</h2>\n",
            i + 1,
            html_escape(section_label)
        ));
        if let Some(val) = obj.get(*key) {
            html.push_str(&render_value_html(val, lang));
        } else {
            html.push_str("<p><em>(not extracted)</em></p>\n");
        }
    }

    html.push_str("</body>\n</html>\n");
    Ok(html)
}

fn lang_attr(lang: Language) -> &'static str {
    match lang {
        Language::Japanese => "ja",
        Language::English => "en",
        Language::ChineseSimplified => "zh-Hans",
        Language::ChineseTraditional => "zh-Hant",
    }
}

fn html_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn render_value_html(val: &serde_json::Value, lang: Language) -> String {
    match val {
        serde_json::Value::Null => String::new(),
        serde_json::Value::Bool(b) => format!("<span>{b}</span>\n"),
        serde_json::Value::Number(n) => format!("<span>{n}</span>\n"),
        serde_json::Value::String(s) if s.is_empty() => String::new(),
        serde_json::Value::String(s) => format!("<span>{}</span>\n", html_escape(s)),

        serde_json::Value::Array(arr) => {
            if arr.is_empty() {
                return String::new();
            }
            if arr.iter().all(|v| v.is_object()) {
                // Columns only for flat items: nested ones would be squeezed
                // to a few characters each, so they are drawn one by one.
                if arr.iter().all(is_flat) {
                    return render_table_html(arr, lang);
                }
                return arr.iter().map(|v| render_value_html(v, lang)).collect();
            }
            // Scalar array → unordered list
            let mut out = String::from("<ul>\n");
            for item in arr {
                let t = value_to_text(item);
                if !t.is_empty() {
                    out.push_str(&format!("<li>{}</li>\n", html_escape(&t)));
                }
            }
            out.push_str("</ul>\n");
            out
        }

        serde_json::Value::Object(obj) => render_object_html(obj, lang),
    }
}

/// Keys that wrap a value and say nothing about it, as in the DOCX output.
fn is_wrapper(key: &str) -> bool {
    key == "FullText" || key == "AdditionalInfo" || TRANSPARENT_KEYS.contains(&key)
}

/// A number or a range, as one text.
fn range_html(obj: &serde_json::Map<String, serde_json::Value>, lang: Language) -> String {
    let range = serde_json::Value::Object(obj.clone());
    let mut out = format!(
        "<span>{}</span>\n",
        html_escape(&numeric_range_text(&range))
    );
    if let Some(info) = obj.get("AdditionalInfo") {
        out.push_str(&render_value_html(info, lang));
    }
    out
}

/// A 2-column key/value table; harumi has no `<dl>`. An object that only wraps
/// its value is drawn as that value.
fn render_object_html(obj: &serde_json::Map<String, serde_json::Value>, lang: Language) -> String {
    if ["ExactValue", "LowerValue", "UpperValue"]
        .iter()
        .any(|k| obj.contains_key(*k))
    {
        return range_html(obj, lang);
    }
    let children: Vec<(&String, String)> = obj
        .iter()
        .map(|(k, v)| (k, render_value_html(v, lang)))
        .filter(|(_, html)| !html.trim().is_empty())
        .collect();
    if children.iter().all(|(k, _)| is_wrapper(k)) {
        return children.into_iter().map(|(_, html)| html).collect();
    }
    let mut out = String::from("<table>\n<tbody>\n");
    for (k, html) in children {
        let html = html.trim();
        if is_wrapper(k) {
            out.push_str(&format!("<tr><td colspan=\"2\">{html}</td></tr>\n"));
        } else {
            let label = html_escape(&translate_key(k, lang));
            out.push_str(&format!(
                "<tr><th class=\"kv-key\">{label}</th><td>{html}</td></tr>\n"
            ));
        }
    }
    out.push_str("</tbody></table>\n");
    out
}

/// Whether every field of the item is text, or a list of text.
fn is_flat(item: &serde_json::Value) -> bool {
    let is_text = |v: &serde_json::Value| !v.is_object() && !v.is_array();
    item.as_object().is_some_and(|fields| {
        fields.values().all(|v| match v {
            serde_json::Value::Array(entries) => entries.iter().all(is_text),
            serde_json::Value::Object(_) => false,
            _ => true,
        })
    })
}

/// A table with a column for every key that any item has.
fn render_table_html(items: &[serde_json::Value], lang: Language) -> String {
    let mut keys: Vec<&String> = Vec::new();
    for key in items
        .iter()
        .filter_map(|v| v.as_object())
        .flat_map(|o| o.keys())
    {
        if !keys.contains(&key) {
            keys.push(key);
        }
    }
    if keys.is_empty() {
        return String::new();
    }
    let mut out = String::from("<table>\n<thead><tr>");
    for k in &keys {
        out.push_str(&format!(
            "<th>{}</th>",
            html_escape(&translate_key(k, lang))
        ));
    }
    out.push_str("</tr></thead>\n<tbody>\n");
    for item in items.iter().filter_map(|v| v.as_object()) {
        out.push_str("<tr>");
        for k in &keys {
            let cell = item.get(*k).map(value_to_text).unwrap_or_default();
            out.push_str(&format!("<td>{}</td>", html_escape(&cell)));
        }
        out.push_str("</tr>\n");
    }
    out.push_str("</tbody></table>\n");
    out
}

fn value_to_text(v: &serde_json::Value) -> String {
    match v {
        serde_json::Value::String(s) => s.clone(),
        serde_json::Value::Number(n) => n.to_string(),
        serde_json::Value::Bool(b) => b.to_string(),
        serde_json::Value::Array(arr) => arr
            .iter()
            .map(value_to_text)
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>()
            .join(", "),
        _ => String::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::SdsRoot;

    #[test]
    fn render_html_empty_sds_produces_valid_html() {
        let sds = SdsRoot::default();
        let html = render_html(&sds, Language::Japanese).unwrap();
        assert!(html.starts_with("<!DOCTYPE html>"));
        assert!(html.contains("安全データシート"));
        assert!(html.contains("</html>"));
    }

    #[test]
    fn render_html_english() {
        let sds = SdsRoot::default();
        let html = render_html(&sds, Language::English).unwrap();
        assert!(html.contains("Safety Data Sheet"));
        assert!(html.contains("lang=\"en\""));
    }

    /// `generate` is reserved for the future CAS/composition SDS-authoring
    /// workflow; the deprecated re-export here must still only ever mean
    /// "render an existing SdsRoot", never build one from scratch.
    #[test]
    #[allow(deprecated)]
    fn deprecated_generate_html_delegates_to_render_html() {
        let sds = SdsRoot::default();
        assert_eq!(
            generate_html(&sds, Language::Japanese).unwrap(),
            render_html(&sds, Language::Japanese).unwrap(),
        );
    }

    #[test]
    fn nested_values_and_later_columns_are_not_dropped() {
        let value = serde_json::json!([
            {"Cas": {"FullText": ["64-17-5", "67-56-1"]}},
            {"Cas": {"FullText": ["7732-18-5"]}, "Formula": "H2O"},
        ]);
        let html = render_value_html(&value, Language::Japanese);
        for text in ["64-17-5", "67-56-1", "7732-18-5", "Formula", "H2O"] {
            assert!(html.contains(text), "{text} is missing: {html}");
        }
        let flat = serde_json::json!([{"Cas": "64-17-5"}, {"Formula": "H2O"}]);
        let html = render_value_html(&flat, Language::English);
        assert!(html.contains("<th>Formula</th>") && html.contains("<td>H2O</td>"));
    }

    #[test]
    fn keys_are_labelled_and_ranges_are_one_text() {
        let value = serde_json::json!({"CompanyName": "A", "FlashPoint": [{
            "NumericRangeWithUnitAndQualifier":
                {"ExactValue": {"ValueSymbol": ">", "Value": 93}, "Unit": "℃"}}]});
        let html = render_value_html(&value, Language::Japanese);
        for text in ["会社名", "引火点", "&gt;93 ℃"] {
            assert!(html.contains(text), "{text} is missing: {html}");
        }
        assert!(!html.contains("ExactValue"), "{html}");
    }

    #[test]
    fn html_escape_special_chars() {
        assert_eq!(html_escape("a < b & c > d"), "a &lt; b &amp; c &gt; d");
        assert_eq!(html_escape("\"quoted\""), "&quot;quoted&quot;");
    }
}
