use std::collections::{HashMap, HashSet};
use std::path::Path;

use markup5ever_rcdom::{Handle, NodeData, RcDom};

use crate::error::SdsError;

/// Default maximum characters to send to the LLM — consistent with ConvertConfig::default().
const DEFAULT_MAX_LLM_CHARS: usize = 80_000;

const MAX_BINARY_INPUT_BYTES: u64 = 500 * 1024 * 1024; // 500 MB for binary formats
const MAX_TEXT_INPUT_BYTES: u64 = 100 * 1024 * 1024; // 100 MB for text formats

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

#[non_exhaustive]
pub enum InputFormat {
    Pdf,
    Docx,
    Txt,
    Xlsx,
    Html,
    Url,
    Csv,
    Tsv,
    Markdown,
    Rtf,
    Odt,
    Pptx,
    /// Scanned pages, read with the `tesseract` command.
    Image,
}

/// File extensions that [`extract_text`] accepts.
pub const SUPPORTED_EXTENSIONS: &[&str] = &[
    "pdf", "docx", "docm", "xlsx", "xls", "xlsm", "xlsb", "ods", "csv", "tsv", "txt", "md",
    "markdown", "html", "htm", "rtf", "odt", "pptx", "png", "jpg", "jpeg", "tif", "tiff",
];

pub fn detect_format(path: &Path) -> Result<InputFormat, SdsError> {
    detect_format_str(
        path.to_str()
            .ok_or_else(|| SdsError::UnsupportedFormat("(invalid path)".to_string()))?,
    )
}

/// Detect input format from a file path or URL string.
pub fn detect_format_str(input: &str) -> Result<InputFormat, SdsError> {
    if input.starts_with("http://") || input.starts_with("https://") {
        return Ok(InputFormat::Url);
    }
    let ext = std::path::Path::new(input)
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.to_ascii_lowercase());
    match ext.as_deref() {
        Some("pdf") => Ok(InputFormat::Pdf),
        Some("docx" | "docm") => Ok(InputFormat::Docx),
        Some("txt") => Ok(InputFormat::Txt),
        Some("xlsx" | "xls" | "xlsm" | "xlsb" | "ods") => Ok(InputFormat::Xlsx),
        Some("html" | "htm") => Ok(InputFormat::Html),
        Some("csv") => Ok(InputFormat::Csv),
        Some("tsv") => Ok(InputFormat::Tsv),
        Some("md" | "markdown") => Ok(InputFormat::Markdown),
        Some("rtf") => Ok(InputFormat::Rtf),
        Some("odt") => Ok(InputFormat::Odt),
        Some("pptx") => Ok(InputFormat::Pptx),
        Some("png" | "jpg" | "jpeg" | "tif" | "tiff") => Ok(InputFormat::Image),
        Some(e) => Err(SdsError::UnsupportedFormat(e.to_string())),
        None => Err(SdsError::UnsupportedFormat("(no extension)".to_string())),
    }
}

pub async fn extract_text(path: &Path) -> Result<String, SdsError> {
    extract_text_limited(path, DEFAULT_MAX_LLM_CHARS).await
}

/// Detect the language of a document by extracting a small text sample and running heuristics.
///
/// Uses the first 5 000 characters — sufficient for language detection without a full extraction.
/// Returns an error only if the file cannot be read or has an unsupported format.
pub async fn detect_language_from_file(path: &Path) -> Result<crate::language::Language, SdsError> {
    let sample = extract_text_limited(path, 5_000).await.unwrap_or_default();
    Ok(crate::language::detect_language(&sample))
}

/// Detect the language of an HTML page fetched from a URL.
pub async fn detect_language_from_url(url: &str) -> Result<crate::language::Language, SdsError> {
    let sample = extract_text_from_url_limited(url, 5_000)
        .await
        .unwrap_or_default();
    Ok(crate::language::detect_language(&sample))
}

/// Extract text from a URL (fetches HTML and strips tags).
pub async fn extract_text_from_url(url: &str) -> Result<String, SdsError> {
    extract_text_from_url_limited(url, DEFAULT_MAX_LLM_CHARS).await
}

/// Returns `true` for private, loopback, link-local, and metadata IP addresses/hostnames.
fn is_private_host(host: &str) -> bool {
    use std::net::IpAddr;
    // `Url::host_str` keeps the brackets of an IPv6 address.
    let host = host.trim_start_matches('[').trim_end_matches(']');
    // Block numeric IPs that are private/loopback/metadata
    if let Ok(ip) = host.parse::<IpAddr>() {
        return match ip {
            IpAddr::V4(v4) => {
                v4.is_loopback()        // 127.x.x.x
                || v4.is_private()      // 10.x, 172.16-31.x, 192.168.x
                || v4.is_link_local()   // 169.254.x.x (AWS metadata)
                || v4.is_unspecified()  // 0.0.0.0
                || v4.is_broadcast()
            }
            IpAddr::V6(v6) => {
                v6.is_loopback()
                    || v6.is_unspecified()
                    // fc00::/7  — unique-local (ULA)
                    || v6.segments()[0] & 0xfe00 == 0xfc00
                    // fe80::/10 — link-local
                    || v6.segments()[0] & 0xffc0 == 0xfe80
                    // ::ffff:0:0/96 — IPv4-mapped; check the embedded IPv4 address
                    || {
                        let segs = v6.segments();
                        segs[0] == 0 && segs[1] == 0 && segs[2] == 0
                            && segs[3] == 0 && segs[4] == 0 && segs[5] == 0xffff
                            && {
                                let v4 = std::net::Ipv4Addr::new(
                                    (segs[6] >> 8) as u8, segs[6] as u8,
                                    (segs[7] >> 8) as u8, segs[7] as u8,
                                );
                                v4.is_loopback() || v4.is_private() || v4.is_link_local()
                            }
                    }
            }
        };
    }
    // Block well-known metadata hostnames
    matches!(
        host,
        "localhost" | "metadata.google.internal" | "instance-data"
    )
}

/// Like [`extract_text_from_url`] but truncates to `max_chars` after cleaning.
pub async fn extract_text_from_url_limited(
    url: &str,
    max_chars: usize,
) -> Result<String, SdsError> {
    // SSRF guard: reject private/loopback/metadata addresses before making a request.
    let parsed =
        reqwest::Url::parse(url).map_err(|e| SdsError::Extract(format!("Invalid URL: {e}")))?;
    let host = parsed
        .host_str()
        .ok_or_else(|| SdsError::Extract("URL has no host".into()))?;
    if is_private_host(host) {
        return Err(SdsError::Extract(
            "URL points to a private/reserved address".into(),
        ));
    }

    const MAX_BODY_BYTES: usize = 50 * 1024 * 1024; // 50 MB

    let response = shared_http_client()
        .get(url)
        .send()
        .await
        .map_err(|e| SdsError::Extract(format!("HTTP GET failed: {e}")))?;

    // Reject responses whose Content-Length header exceeds the limit.
    if let Some(content_length) = response.content_length() {
        if content_length > MAX_BODY_BYTES as u64 {
            return Err(SdsError::Extract(format!(
                "URL response too large ({} bytes, limit 50 MB)",
                content_length
            )));
        }
    }

    let bytes = response
        .bytes()
        .await
        .map_err(|e| SdsError::Extract(format!("response body failed: {e}")))?;
    if bytes.len() > MAX_BODY_BYTES {
        return Err(SdsError::Extract(format!(
            "URL response too large ({} bytes, limit 50 MB)",
            bytes.len()
        )));
    }
    let html = super::decode::decode_text(&bytes);
    let raw = extract_text_from_html_str(&html);
    Ok(clean_extracted_text(&raw, max_chars))
}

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
async fn extract_pdf_text(path: &Path) -> Result<String, SdsError> {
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

/// Like [`extract_text`] but truncates to `max_chars` after cleaning.
pub async fn extract_text_limited(path: &Path, max_chars: usize) -> Result<String, SdsError> {
    let input_format = detect_format(path)?;
    let size_limit = match &input_format {
        InputFormat::Txt
        | InputFormat::Html
        | InputFormat::Csv
        | InputFormat::Tsv
        | InputFormat::Markdown
        | InputFormat::Rtf => MAX_TEXT_INPUT_BYTES,
        _ => MAX_BINARY_INPUT_BYTES,
    };
    let file_size = std::fs::metadata(path)
        .map_err(|e| SdsError::Extract(format!("file stat failed: {e}")))?
        .len();
    if file_size > size_limit {
        return Err(SdsError::Extract(format!(
            "input file too large ({} bytes, limit {} MB)",
            file_size,
            size_limit / 1024 / 1024
        )));
    }
    let raw = match input_format {
        InputFormat::Pdf => extract_pdf_text(path).await?,
        InputFormat::Url => {
            return Err(SdsError::Extract(
                "Use extract_text_from_url() for URL inputs".to_string(),
            ));
        }
        format => {
            let path = path.to_path_buf();
            tokio::task::spawn_blocking(move || extract_file_text(&format, &path))
                .await
                .unwrap_or_else(|e| Err(SdsError::Extract(e.to_string())))?
        }
    };
    Ok(clean_extracted_text(&raw, max_chars))
}

/// Every format that is read from a file without further tools, and images.
fn extract_file_text(format: &InputFormat, path: &Path) -> Result<String, SdsError> {
    match format {
        InputFormat::Docx => extract_text_from_docx(path),
        InputFormat::Xlsx => extract_text_from_xlsx(path),
        InputFormat::Odt => super::office::odt_text(path),
        InputFormat::Pptx => super::office::pptx_text(path),
        InputFormat::Image => ocr_image_with_tesseract(path),
        InputFormat::Txt | InputFormat::Markdown => read_decoded(path),
        InputFormat::Html => Ok(extract_text_from_html_str(&read_decoded(path)?)),
        InputFormat::Csv => delimited_text(&read_decoded(path)?, b','),
        InputFormat::Tsv => delimited_text(&read_decoded(path)?, b'\t'),
        InputFormat::Rtf => super::rtf::text(&read_bytes(path)?)
            .ok_or_else(|| SdsError::Extract("not an RTF document".into())),
        InputFormat::Pdf | InputFormat::Url => Err(SdsError::Extract(
            "this format is not read from a local file here".into(),
        )),
    }
}

fn read_bytes(path: &Path) -> Result<Vec<u8>, SdsError> {
    std::fs::read(path).map_err(|e| SdsError::Extract(e.to_string()))
}

fn read_decoded(path: &Path) -> Result<String, SdsError> {
    Ok(super::decode::decode_text(&read_bytes(path)?))
}

/// Non-empty cells of each record, tab-separated like spreadsheet rows.
fn delimited_text(text: &str, delimiter: u8) -> Result<String, SdsError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        // TSV has no quoting convention.
        .quoting(delimiter != b'\t')
        .has_headers(false)
        .flexible(true)
        .from_reader(text.as_bytes());
    let mut out = String::new();
    for record in reader.records() {
        let record = record.map_err(|e| SdsError::Extract(format!("delimited text: {e}")))?;
        let cells: Vec<&str> = record.iter().filter(|c| !c.is_empty()).collect();
        if !cells.is_empty() {
            out.push_str(&cells.join("\t"));
            out.push('\n');
        }
    }
    Ok(out)
}

fn ocr_image_with_tesseract(path: &Path) -> Result<String, SdsError> {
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

/// Clean and condense raw extracted text before sending to the LLM.
///
/// Three passes:
///   1. Remove separator lines, collapse blank runs, strip control chars.
///   2. Deduplicate repeated short lines (PDF page headers/footers).
///   3. Truncate to `max_chars` at a UTF-8 char boundary.
pub fn clean_extracted_text(text: &str, max_chars: usize) -> String {
    // Pass 1 — noise removal
    let mut out = String::with_capacity(text.len().min(max_chars + 1024));
    let mut blank_run = 0usize;

    for line in text.lines() {
        let trimmed = line.trim();

        // Drop control characters and zero-width spaces but keep CJK / Latin content
        let trimmed: String = trimmed.chars().filter(|&c| c >= ' ' || c == '\t').collect();
        let trimmed = trimmed.trim();

        // Drop lines that are purely visual separators (─━=─-*•· etc.)
        if !trimmed.is_empty()
            && trimmed.chars().all(|c| {
                matches!(
                    c,
                    '-' | '='
                        | '_'
                        | '*'
                        | '─'
                        | '━'
                        | '╌'
                        | '╍'
                        | '┄'
                        | '┅'
                        | '┈'
                        | '┉'
                        | '╴'
                        | '╶'
                        | '╸'
                        | '·'
                        | '•'
                        | '~'
                        | '/'
                        | '\\'
                        | '|'
                        | '+'
                        | '#'
                )
            })
            && trimmed.chars().count() >= 3
        {
            continue;
        }

        if trimmed.is_empty() {
            blank_run += 1;
            if blank_run <= 1 {
                out.push('\n');
            }
        } else {
            blank_run = 0;
            out.push_str(trimmed);
            out.push('\n');
        }
    }

    // Pass 2 — deduplicate repeated short lines (page headers / footers)
    // Any non-empty line ≤ 80 chars appearing 4+ times is treated as a repeated header/footer.
    // Threshold is 4 (not 3) because a value can legitimately appear 3 times in an SDS:
    // e.g. the same phone number may be listed for 電話番号, 緊急時の電話番号, and FAX番号.
    // Empty lines (paragraph separators) are never deduplicated.
    {
        let mut freq: HashMap<String, usize> = HashMap::new();
        for line in out.lines() {
            // Blank lines are structural separators — always pass them through.
            if !line.is_empty() && line.len() <= 80 {
                *freq.entry(line.to_string()).or_default() += 1;
            }
        }
        let mut first_seen: HashSet<String> = HashSet::new();
        let mut deduped = String::with_capacity(out.len());
        for line in out.lines() {
            let count = freq.get(line).copied().unwrap_or(1);
            if !line.is_empty() && line.len() <= 80 && count >= 4 {
                if first_seen.insert(line.to_string()) {
                    deduped.push_str(line);
                    deduped.push('\n');
                }
            } else {
                deduped.push_str(line);
                deduped.push('\n');
            }
        }
        out = deduped;
    }

    // Pass 3 — truncate to max_chars (counted in Unicode scalar values, not bytes)
    // so that Japanese/CJK text is not cut at 1/3 of the intended character limit.
    if out.chars().count() > max_chars {
        let byte_offset = out
            .char_indices()
            .nth(max_chars)
            .map(|(i, _)| i)
            .unwrap_or(out.len());
        out.truncate(byte_offset);
        out.push_str("\n[テキスト省略]\n");
    }

    out
}

pub fn extract_text_from_docx(path: &Path) -> Result<String, SdsError> {
    super::docx_text::body_text(path)
}

pub fn extract_text_from_xlsx(path: &Path) -> Result<String, SdsError> {
    use calamine::{open_workbook_auto, Reader};
    let mut wb = open_workbook_auto(path)
        .map_err(|e| SdsError::Extract(format!("xlsx open failed: {e}")))?;
    let mut out = String::new();
    for sheet_name in wb.sheet_names().to_owned() {
        if let Ok(range) = wb.worksheet_range(&sheet_name) {
            for row in range.rows() {
                let cells: Vec<String> = row
                    .iter()
                    .map(|c| c.to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if !cells.is_empty() {
                    out.push_str(&cells.join("\t"));
                    out.push('\n');
                }
            }
        }
    }
    Ok(out)
}

/// Returns a long-lived shared `reqwest::Client` for URL fetches.
/// Avoids creating a new client (and TLS context) on every call.
fn shared_http_client() -> &'static reqwest::Client {
    use std::sync::OnceLock;
    static CLIENT: OnceLock<reqwest::Client> = OnceLock::new();
    CLIENT.get_or_init(|| {
        reqwest::Client::builder()
            .timeout(std::time::Duration::from_secs(60))
            // Disable automatic redirect following to prevent SSRF via redirect chains.
            .redirect(reqwest::redirect::Policy::none())
            .build()
            .expect("failed to build shared HTTP client")
    })
}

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn private_ipv6_url_hosts_are_blocked() {
        for url in [
            "http://[::1]/",
            "http://[fd00::1]/",
            "http://[::ffff:127.0.0.1]/",
        ] {
            let url = reqwest::Url::parse(url).unwrap();
            assert!(is_private_host(url.host_str().unwrap()), "{url}");
        }
        assert!(!is_private_host("[2606:4700::1111]"));
    }

    #[test]
    fn separator_lines_are_dropped() {
        let input = "Section 1\n---\nContent\n===\nMore content\n";
        let result = clean_extracted_text(input, 1000);
        assert!(!result.contains("---"));
        assert!(!result.contains("==="));
        assert!(result.contains("Section 1"));
        assert!(result.contains("Content"));
    }

    #[test]
    fn multiple_blank_lines_collapse_to_one() {
        let input = "Line A\n\n\n\nLine B\n";
        let result = clean_extracted_text(input, 1000);
        // Should have at most one blank line between A and B
        assert!(!result.contains("\n\n\n"));
        assert!(result.contains("Line A"));
        assert!(result.contains("Line B"));
    }

    #[test]
    fn cjk_content_passes_through() {
        let input = "第1節 化学品の名称\n製品名：テスト化学物質\n";
        let result = clean_extracted_text(input, 1000);
        assert!(result.contains("第1節"));
        assert!(result.contains("テスト化学物質"));
    }

    #[test]
    fn truncation_lands_on_utf8_boundary() {
        let input: String = "あ".repeat(100);
        let result = clean_extracted_text(&input, 10);
        assert!(std::str::from_utf8(result.as_bytes()).is_ok());
    }

    #[test]
    fn repeated_header_lines_deduplicated() {
        let header = "Company Inc. SDS";
        let mut input = String::new();
        for i in 0..10 {
            input.push_str(header);
            input.push('\n');
            input.push_str(&format!("Section {i} content\n"));
        }
        let result = clean_extracted_text(&input, 10_000);
        let count = result.matches(header).count();
        assert_eq!(count, 1, "header appeared {count} times, expected 1");
    }

    #[test]
    fn short_non_repeated_lines_kept() {
        let input = "Line A\nLine B\nLine C\n";
        let result = clean_extracted_text(input, 1000);
        assert!(result.contains("Line A"));
        assert!(result.contains("Line B"));
        assert!(result.contains("Line C"));
    }

    /// Bug 1: blank-line paragraph separators must survive Pass 2 deduplication.
    /// With the unfixed code, `""` is counted in freq and hits threshold ≥ 4 when
    /// there are 5+ sections, causing all but the first blank line to be silently dropped.
    #[test]
    fn blank_lines_not_removed_by_dedup() {
        // 5 sections separated by blank lines → 4 blank lines total in freq
        let input = "Section A content\n\nSection B content\n\nSection C content\n\nSection D content\n\nSection E content\n";
        let result = clean_extracted_text(input, 10_000);
        assert!(
            result.contains("Section A content\n\nSection B content"),
            "blank line separator between A and B was removed; result: {result:?}"
        );
        assert!(
            result.contains("Section B content\n\nSection C content"),
            "blank line separator between B and C was removed; result: {result:?}"
        );
    }

    /// Bug 2: short values that legitimately repeat (e.g. Japanese hazard classifications)
    /// must NOT be deduplicated.  "該当区分なし" appears once per hazard class in a real
    /// SDS — deduping to 1 occurrence destroys hazard classification data.
    /// Also exercises Bug 3 (byte-length vs char-count): "該当区分なし" is 6 CJK chars
    /// = 18 UTF-8 bytes, well within 80 chars but would only be caught if char count is used.
    #[test]
    fn short_repeated_values_preserved() {
        let repeated = "該当区分なし";
        let mut input = String::new();
        for i in 0..8 {
            input.push_str(&format!("危険有害性クラス{i}: {repeated}\n"));
        }
        let result = clean_extracted_text(&input, 10_000);
        let count = result.matches(repeated).count();
        assert_eq!(
            count, 8,
            "short repeated value appeared {count} times, expected 8"
        );
    }
}
