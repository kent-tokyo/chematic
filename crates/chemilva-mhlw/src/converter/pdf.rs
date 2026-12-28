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
    let html = jis_inequalities(&render_html(sds, lang)?);
    let font_bytes = load_cjk_font()?;
    let options = harumi::HtmlRenderOptions {
        font_bytes,
        // Nested tables need the smaller size to keep their keys on one line.
        body_font_size: 9.0,
        ..Default::default()
    };
    harumi::render_html_to_pdf(&html, options)
        .map_err(|e| SdsError::Extract(format!("PDF render error: {e}")))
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
        if let Ok(data) = std::fs::read(path) {
            return Ok(data);
        }
    }
    Err(SdsError::Extract(
        "No CJK font found for PDF generation. Install Hiragino or Arial Unicode \
         (macOS), Meiryo (Windows), or Noto Sans CJK or IPA Gothic (Linux, \
         fonts-noto-cjk or fonts-japanese-gothic)."
            .into(),
    ))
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
    /// Skipped where no CJK font is installed.
    #[test]
    fn nested_tables_render() {
        if load_cjk_font().is_err() {
            return;
        }
        let sds: SdsRoot = serde_json::from_str(include_str!(
            "../../../../tests/chemilva/mhlw/docs/populated.json"
        ))
        .unwrap();
        for lang in [Language::Japanese, Language::English] {
            assert!(render_pdf(&sds, lang).unwrap().starts_with(b"%PDF"));
        }
    }

    #[test]
    fn inequalities_use_the_forms_japanese_fonts_have() {
        assert_eq!(jis_inequalities("≤1 ≥2 <3"), "≦1 ≧2 <3");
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
