//! PDF text, with `pdftotext` and OCR as fallbacks, and image OCR.

use std::path::Path;

use super::read_decoded;
use crate::error::SdsError;

/// Character count below which we assume a PDF is image-only and attempt OCR.
const OCR_FALLBACK_THRESHOLD: usize = 200;

/// Prefer pdftotext (Poppler) over harumi when pdftotext gives at least
/// this fraction of harumi's character count.  pdftotext is a more mature
/// extractor that preserves label-value adjacency in table-layout PDFs (e.g.
/// it emits "推奨用途及び使用上の制限 シランカップリング剤" on one line, whereas
/// harumi lists column headers as a block and values separately later).
/// Only fall back to harumi when pdftotext gives substantially less text
/// (likely because it failed or the PDF uses non-standard encoding).
const PDFTOTEXT_MIN_FRACTION: usize = 75; // prefer pdftotext when pt ≥ 75 % of harumi

/// Text of every page, in reading order. Blank when the PDF has no text layer.
fn pdf_text(path: &Path) -> harumi::Result<String> {
    let document = harumi::Document::from_file(path)?;
    let mut out = String::new();
    for page in 1..=document.page_count() {
        out.push_str(&document.extract_text_ordered(page)?);
        out.push('\n');
    }
    Ok(out)
}

/// Text layer first, then `pdftotext` and OCR when installed.
pub(super) async fn extract_pdf_text(path: &Path) -> Result<String, SdsError> {
    let path_a = path.to_path_buf();
    let path_b = path.to_path_buf();
    let path_c = path.to_path_buf();

    // ① Try text-based extraction with harumi.
    //   harumi can panic on unsupported font encodings (e.g. 90ms-RKSJ-H,
    //   FromUtf8Error for Shift-JIS PDFs).  We use catch_unwind so that:
    //   a) the panic does not propagate as a tokio task failure, and
    //   b) a debug log message is emitted instead of a noisy panic backtrace.
    //   (Rust's default panic hook still prints to stderr before catch_unwind runs;
    //   this is a known limitation — the fallback logic is correct regardless.)
    let raw = tokio::task::spawn_blocking(move || {
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| pdf_text(&path_a))) {
            Ok(Ok(text)) => text,
            Ok(Err(e)) => {
                tracing::debug!("harumi error: {e}; will try pdftotext/OCR");
                String::new()
            }
            Err(_) => {
                tracing::debug!(
                    "harumi panicked (unsupported font encoding?); \
                     will try pdftotext/OCR"
                );
                String::new()
            }
        }
    })
    .await
    .unwrap_or_default(); // JoinError on task cancellation → empty string

    let harumi_chars = raw.trim().chars().count();

    // ② Always try pdftotext (poppler) regardless of harumi result.
    //   pdftotext handles CID/Shift-JIS fonts and preserves table cell values
    //   that harumi sometimes drops (returning only column headers).
    //   If pdftotext returns substantially more text (≥ PDFTOTEXT_PREFER_RATIO ×),
    //   we prefer it — this catches table-layout PDFs where harumi is garbled.
    //   pdftotext is silently skipped if not installed.
    let pt_text = tokio::task::spawn_blocking(move || pdftotext_fallback(&path_b))
        .await
        .unwrap_or(None);

    let raw = if let Some(pt) = pt_text {
        let pt_chars = pt.trim().chars().count();
        // Prefer pdftotext when:
        //   a) harumi returned sparse/empty text (< OCR_FALLBACK_THRESHOLD), OR
        //   b) pdftotext gives at least PDFTOTEXT_MIN_FRACTION % as many chars.
        // Rationale: pdftotext (Poppler) preserves label-value adjacency in table-layout
        // PDFs, making it easier for the LLM to pair fields with their values.
        // Only keep harumi when pdftotext gives substantially less text (likely failed).
        let prefer_pt = harumi_chars < OCR_FALLBACK_THRESHOLD
            || (pt_chars >= OCR_FALLBACK_THRESHOLD
                && pt_chars.saturating_mul(100)
                    >= harumi_chars.saturating_mul(PDFTOTEXT_MIN_FRACTION));
        if prefer_pt {
            tracing::debug!(harumi_chars, pt_chars, "pdftotext preferred over harumi");
            pt
        } else {
            tracing::debug!(
                harumi_chars,
                pt_chars,
                "harumi preferred over pdftotext (insufficient pdftotext output)"
            );
            raw
        }
    } else {
        raw
    };

    // ③ Sparse text: likely a scanned PDF — attempt OCR fallback.
    let raw = if raw.trim().chars().count() < OCR_FALLBACK_THRESHOLD {
        let ocr = tokio::task::spawn_blocking(move || ocr_pdf_with_tesseract(&path_c))
            .await
            .unwrap_or_else(|e| Err(SdsError::Extract(e.to_string())));

        match ocr {
            Ok(text) if !text.trim().is_empty() => text,
            Err(e) => {
                // Tesseract is unavailable — signal that vision OCR may help.
                return Err(SdsError::ImageOnlyPdf(e.to_string()));
            }
            Ok(_) => raw, // tesseract ran but produced nothing; keep sparse text
        }
    } else {
        raw
    };
    Ok(raw)
}

pub(super) fn ocr_image_with_tesseract(path: &Path) -> Result<String, SdsError> {
    let tmp = tempfile::tempdir().map_err(|e| SdsError::Extract(format!("OCR tmpdir: {e}")))?;
    let stem = tmp.path().join("ocr");
    // An absolute path cannot be mistaken for a tesseract option.
    let path = std::path::absolute(path).map_err(|e| SdsError::Extract(e.to_string()))?;
    try_tesseract(&path, &stem, "jpn+eng").or_else(|_| try_tesseract(&path, &stem, "eng"))?;
    read_decoded(&stem.with_extension("txt"))
}

// ---------------------------------------------------------------------------
// pdftotext fallback (poppler)
// ---------------------------------------------------------------------------

/// Extract text from a PDF using the `pdftotext` CLI (part of poppler-utils).
///
/// This is used as a middle tier when `harumi` fails or returns sparse text
/// on PDFs that use CID fonts (e.g. Shift-JIS encoded Japanese PDFs).  The `-utf8`
/// flag instructs pdftotext to always output UTF-8, handling the encoding conversion
/// that `harumi` cannot perform.
///
/// Returns `None` if:
/// - `pdftotext` is not installed (silently ignored; caller falls through to OCR)
/// - the command exits with a non-zero status
/// - the output is empty or whitespace-only
fn pdftotext_fallback(path: &Path) -> Option<String> {
    let path_str = path.to_str()?;
    // Note: `-utf8` was removed because poppler ≥ 24 no longer recognises it
    // and exits with code 99 (unknown option), causing silent fallback failure.
    // Modern pdftotext writes UTF-8 by default.
    let out = std::process::Command::new("pdftotext")
        .args([path_str, "-"]) // "-" writes to stdout
        .output()
        .ok()?;
    if !out.status.success() {
        return None;
    }
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    if text.trim().is_empty() {
        None
    } else {
        Some(text)
    }
}

// ---------------------------------------------------------------------------
// OCR fallback (pdftoppm + tesseract CLI)
// ---------------------------------------------------------------------------

/// Convert every page of a PDF to PNG with pdftoppm, then OCR with tesseract.
///
/// Returns `Err` with an install hint if either tool is absent.
/// Returns `Ok("")` only when tesseract ran but produced no text.
fn ocr_pdf_with_tesseract(pdf_path: &Path) -> Result<String, SdsError> {
    use std::path::PathBuf;

    let tmp = tempfile::tempdir().map_err(|e| SdsError::Extract(format!("OCR tmpdir: {e}")))?;

    let page_prefix = tmp.path().join("page");

    // Step 1 — rasterise PDF pages to PNG at 300 dpi.
    let status = std::process::Command::new("pdftoppm")
        .args([
            "-r",
            "300",
            "-png",
            pdf_path.to_str().unwrap_or(""),
            page_prefix.to_str().unwrap_or(""),
        ])
        .status()
        .map_err(|e| {
            SdsError::Extract(format!(
                "pdftoppm not found ({e}). \
             Install poppler: `brew install poppler` / `apt install poppler-utils` / \
             https://github.com/oschwartz10612/poppler-windows/releases"
            ))
        })?;

    if !status.success() {
        return Err(SdsError::Extract(format!("pdftoppm exited with {status}")));
    }

    // Step 2 — collect PNG files in page order.
    let mut pngs: Vec<PathBuf> = std::fs::read_dir(tmp.path())
        .map_err(|e| SdsError::Extract(e.to_string()))?
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("png"))
                .unwrap_or(false)
        })
        .collect();
    pngs.sort();

    if pngs.is_empty() {
        return Err(SdsError::Extract("pdftoppm produced no images".to_string()));
    }

    // Step 3 — OCR each page and concatenate.
    let ocr_stem = tmp.path().join("ocr");
    let mut combined = String::new();

    for png in &pngs {
        // Try jpn+eng first (common for Japanese SDS); fall back to eng-only.
        let ok = try_tesseract(png, &ocr_stem, "jpn+eng")
            .or_else(|_| try_tesseract(png, &ocr_stem, "eng"))
            .is_ok();

        if ok {
            let txt = ocr_stem.with_extension("txt");
            if let Ok(page_text) = std::fs::read_to_string(&txt) {
                combined.push_str(&page_text);
                combined.push('\n');
            }
        }
    }

    // tmp dir is cleaned up on drop.
    Ok(combined)
}

fn try_tesseract(input: &Path, output_stem: &Path, lang: &str) -> Result<(), SdsError> {
    let status = std::process::Command::new("tesseract")
        .arg(input.to_str().unwrap_or(""))
        .arg(output_stem.to_str().unwrap_or(""))
        .args(["-l", lang])
        .status()
        .map_err(|e| {
            SdsError::Extract(format!(
                "tesseract not found ({e}). \
             Install: `brew install tesseract tesseract-lang` / \
             `apt install tesseract-ocr tesseract-ocr-jpn` / \
             https://github.com/UB-Mannheim/tesseract/wiki"
            ))
        })?;

    if !status.success() {
        return Err(SdsError::Extract(format!(
            "tesseract exited with {status} (lang={lang}; \
             ensure the language pack is installed)"
        )));
    }
    Ok(())
}
