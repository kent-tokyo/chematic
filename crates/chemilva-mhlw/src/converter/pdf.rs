/// Pure-Rust PDF generation via harumi's `html` feature.
use crate::error::SdsError;
use crate::language::Language;
use crate::schema::SdsRoot;

use super::html::render_html;

/// Renamed to [`render_pdf`]; kept as a thin compat wrapper during the deprecation window.
#[deprecated(
    note = "renamed to render_pdf — \"generate\" is now reserved for the CAS/composition SDS-authoring feature"
)]
pub fn generate_pdf(sds: &SdsRoot, lang: Language) -> Result<Vec<u8>, SdsError> {
    render_pdf(sds, lang)
}

/// Generate a PDF document from an [`SdsRoot`] in the given language.
///
/// Converts the SDS to HTML via [`render_html`] and renders it to PDF bytes
/// using harumi. A system CJK font is loaded automatically; returns an error if
/// none can be found.
pub fn render_pdf(sds: &SdsRoot, lang: Language) -> Result<Vec<u8>, SdsError> {
    let html = jis_inequalities(&tables_to_paragraphs(&render_html(sds, lang)?));
    let font_bytes = load_cjk_font()?;
    let options = harumi::HtmlRenderOptions {
        font_bytes,
        ..Default::default()
    };
    harumi::render_html_to_pdf(&html, options)
        .map_err(|e| SdsError::Extract(format!("PDF render error: {e}")))
}

/// harumi sizes columns by content, which squeezes the labels of long SDS
/// tables, and cannot lay out deeply nested tables. So every table of our own
/// (escaped) HTML becomes one `key: value` paragraph per row.
fn tables_to_paragraphs(html: &str) -> String {
    let (mut open, mut key) = (false, false);
    let mut out = String::with_capacity(html.len());
    let close = |out: &mut String, open: &mut bool| {
        if std::mem::take(open) {
            out.push_str("</p>");
        }
    };
    for (index, piece) in html.split('<').enumerate() {
        let Some((tag, text)) = piece.split_once('>').filter(|_| index > 0) else {
            if index > 0 {
                out.push('<');
            }
            out.push_str(piece);
            continue;
        };
        match tag.split_whitespace().next().unwrap_or_default() {
            "table" | "/table" | "/tr" => close(&mut out, &mut open),
            "th" | "td" => {
                key |= tag.contains("kv-key");
                if !std::mem::replace(&mut open, true) {
                    out.push_str("<p>");
                }
            }
            "/th" => out.push_str(if std::mem::take(&mut key) { ": " } else { " " }),
            "/td" => out.push(' '),
            // A list inside a paragraph loses its item breaks.
            "ul" => {
                close(&mut out, &mut open);
                out.push_str("<ul>");
            }
            "tr" | "thead" | "/thead" | "tbody" | "/tbody" => {}
            _ => {
                out.push('<');
                out.push_str(tag);
                out.push('>');
            }
        }
        out.push_str(text);
    }
    out
}

/// Japanese fonts such as IPA Gothic have `≦` and `≧` but not `≤` and `≥`, and
/// harumi drops a character its font lacks. The two forms mean the same.
fn jis_inequalities(html: &str) -> String {
    html.replace('≤', "≦").replace('≥', "≧")
}

fn load_cjk_font() -> Result<Vec<u8>, SdsError> {
    #[cfg(target_os = "macos")]
    let candidates: &[&str] = &[
        "/System/Library/Fonts/ヒラギノ角ゴシック W4.ttc",
        "/System/Library/Fonts/ヒラギノ角ゴシック W3.ttc",
        "/System/Library/Fonts/Hiragino Sans GB.ttc",
        "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
        "/Library/Fonts/Arial Unicode.ttf",
    ];
    #[cfg(target_os = "windows")]
    let candidates: &[&str] = &[
        "C:/Windows/Fonts/meiryo.ttc",
        "C:/Windows/Fonts/YuGothM.ttc",
        "C:/Windows/Fonts/msgothic.ttc",
    ];
    #[cfg(not(any(target_os = "macos", target_os = "windows")))]
    let candidates: &[&str] = &[
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSansCJKjp-Regular.otf",
        "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/fonts-japanese-gothic.ttf",
    ];
    for path in candidates {
        match std::fs::read(path) {
            Ok(data) if has_glyf_table(&data) => return Ok(data),
            _ => {}
        }
    }
    Err(SdsError::Extract(
        "No TrueType CJK font found for PDF generation (CFF/OpenType fonts such as \
         Hiragino or Noto Sans CJK cannot be embedded). Install Arial Unicode (macOS), \
         Meiryo (Windows), or IPA Gothic (Linux, fonts-japanese-gothic)."
            .into(),
    ))
}

/// Whether the font (or the first face of a collection) has TrueType outlines.
/// harumi can only subset those.
fn has_glyf_table(data: &[u8]) -> bool {
    let number = |at: usize, len: usize| {
        data.get(at..at.checked_add(len)?).map(|b| {
            b.iter()
                .fold(0usize, |n, byte| (n << 8) | usize::from(*byte))
        })
    };
    let start = if data.starts_with(b"ttcf") {
        number(12, 4)
    } else {
        Some(0)
    };
    let Some(start) = start else { return false };
    let tables = number(start.saturating_add(4), 2).unwrap_or(0);
    (0..tables).any(|i| {
        let at = start.saturating_add(12 + 16 * i);
        data.get(at..at.saturating_add(4)) == Some(b"glyf")
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `generate` is reserved for the future CAS/composition SDS-authoring
    /// workflow; the deprecated re-export here must still only ever mean
    /// "render an existing SdsRoot", never build one from scratch.
    ///
    /// This is a success/failure parity check rather than a byte comparison:
    /// `render_pdf` depends on a system CJK font (`load_cjk_font` above) that
    /// may be absent in CI, so both calls must agree on outcome regardless
    /// of whether a font is installed on the machine running the test.
    #[test]
    fn tables_become_paragraphs() {
        let row = |k: &str, v: &str| format!("<tr><th class=\"kv-key\">{k}</th><td>{v}</td></tr>");
        let inner = format!("<table>{}</table>", row("k", "x &lt; y"));
        let nested = format!("<h2>t</h2><table>{}</table>", row("a", &inner));
        assert_eq!(
            tables_to_paragraphs(&nested),
            "<h2>t</h2><p>a: </p><p>k: x &lt; y </p> "
        );
    }

    #[test]
    fn list_items_in_a_cell_stay_apart() {
        let list = "<table><tr><td><ul><li>64-17-5</li><li>67-56-1</li></ul></td></tr></table>";
        assert_eq!(
            tables_to_paragraphs(list),
            "<p></p><ul><li>64-17-5</li><li>67-56-1</li></ul> "
        );
    }

    #[test]
    fn inequalities_use_the_forms_japanese_fonts_have() {
        assert_eq!(jis_inequalities("≤1 ≥2 <3"), "≦1 ≧2 <3");
    }

    #[test]
    fn only_fonts_with_glyf_outlines_are_accepted() {
        let font = |tag: &[u8]| [&[0, 1, 0, 0, 0, 1], &[0; 6][..], tag, &[0; 12]].concat();
        assert!(has_glyf_table(&font(b"glyf")));
        assert!(!has_glyf_table(&font(b"CFF ")));
        assert!(!has_glyf_table(b"ttcf"));
    }

    #[test]
    #[allow(deprecated)]
    fn deprecated_generate_pdf_delegates_to_render_pdf() {
        let sds = SdsRoot::default();
        assert_eq!(
            generate_pdf(&sds, Language::Japanese).is_ok(),
            render_pdf(&sds, Language::Japanese).is_ok(),
        );
    }
}
