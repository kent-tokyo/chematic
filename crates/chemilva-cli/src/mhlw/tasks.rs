//! Task runners for `chemilva mhlw`, ported from `sdsforge` 0.5.0
//! (`sdsforge/src/tasks.rs`, commit 8c4d441). The desktop app and
//! `eval-corpus` were not ported.
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::Context as _;
use chrono::Local;
use walkdir::WalkDir;

use chemilva_mhlw::{
    ConversionReport, ConvertConfig, Finding, GenerationArtifacts, Language, ProductInput,
    ReleaseStatus, SdsError, SdsRoot, SourceCountry, UnavailableNormalizer,
    build_generation_artifacts, build_generation_report, compute_evidence_summary,
    compute_release_status, convert_from_json, convert_from_template, convert_pdf_to_json_vision,
    convert_to_json_with_report, convert_url_to_json,
    converter::{
        AnthropicBackend, CorrectionConfig, LlmBackend, LlmConfig, OpenAiCompatBackend,
        openai_compat_url,
    },
    detect_language, detect_language_from_file, detect_language_from_url, enrich_composition,
    extract_text, generate_from_resolved_input, generate_with_detailed_enrichment,
    prune_empty_fields, sha256_hex, validate_product_input, validate_typed,
};

// ---------------------------------------------------------------------------
// Shared enums (Provider, Quality) — used by both CLI and GUI
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Default, Debug)]
pub enum Provider {
    #[default]
    Anthropic,
    Openai,
    Gemini,
    Mistral,
    Groq,
    Cohere,
    Local,
}

impl Provider {
    pub fn api_key_env(self) -> &'static str {
        match self {
            Provider::Anthropic => "ANTHROPIC_API_KEY",
            Provider::Openai => "OPENAI_API_KEY",
            Provider::Gemini => "GEMINI_API_KEY",
            Provider::Mistral => "MISTRAL_API_KEY",
            Provider::Groq => "GROQ_API_KEY",
            Provider::Cohere => "COHERE_API_KEY",
            Provider::Local => "LOCAL_LLM_API_KEY",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Provider::Anthropic => "anthropic",
            Provider::Openai => "openai",
            Provider::Gemini => "gemini",
            Provider::Mistral => "mistral",
            Provider::Groq => "groq",
            Provider::Cohere => "cohere",
            Provider::Local => "local",
        }
    }

    pub fn default_model(self, quality: Quality) -> &'static str {
        match self {
            Provider::Anthropic => quality.anthropic_model(),
            Provider::Openai => "gpt-4o-mini",
            Provider::Gemini => "gemini-2.0-flash",
            Provider::Mistral => "mistral-small-latest",
            Provider::Groq => "llama-3.3-70b-versatile",
            Provider::Cohere => "command-r-plus",
            Provider::Local => "llama3",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Default, Debug)]
pub enum Quality {
    Low,
    #[default]
    Medium,
    High,
    /// Maximum — for very long SDS documents (e.g. multi-section Chinese GB/T 16483).
    /// Uses max_tokens=65_536 and max_chars=120_000.
    Max,
}

impl Quality {
    pub fn label(self) -> &'static str {
        match self {
            Quality::Low => "low",
            Quality::Medium => "medium",
            Quality::High => "high",
            Quality::Max => "max",
        }
    }

    pub fn max_chars(self) -> usize {
        match self {
            Quality::Low => 15_000,
            Quality::Medium => 30_000,
            Quality::High => 60_000,
            Quality::Max => 120_000,
        }
    }

    pub fn max_tokens(self) -> u32 {
        match self {
            Quality::Low => 8_192,
            Quality::Medium => 32_768, // raised from 16_384: complex zh-cn/zh-tw SDSs exceed 16k
            Quality::High => 32_768,
            Quality::Max => 65_536,
        }
    }

    pub fn anthropic_model(self) -> &'static str {
        match self {
            Quality::High | Quality::Max => "claude-sonnet-4-6",
            _ => "claude-haiku-4-5-20251001",
        }
    }
}

// ---------------------------------------------------------------------------
// Backend (enum-dispatch wrapper — private to this module)
// ---------------------------------------------------------------------------

enum BackendKind {
    Anthropic(AnthropicBackend),
    OpenAiCompat(OpenAiCompatBackend),
}

impl LlmBackend for BackendKind {
    async fn complete(&self, system: &str, user: &str) -> Result<String, SdsError> {
        match self {
            Self::Anthropic(b) => b.complete(system, user).await,
            Self::OpenAiCompat(b) => b.complete(system, user).await,
        }
    }
}

fn build_backend(
    provider: Provider,
    api_key: String,
    llm_config: LlmConfig,
    base_url: Option<String>,
) -> BackendKind {
    match provider {
        Provider::Anthropic => BackendKind::Anthropic(AnthropicBackend::new(api_key, llm_config)),
        Provider::Gemini => {
            BackendKind::OpenAiCompat(OpenAiCompatBackend::gemini(api_key, llm_config))
        }
        other => {
            let key: Option<&'static str> = match other {
                Provider::Openai => Some("openai"),
                Provider::Mistral => Some("mistral"),
                Provider::Groq => Some("groq"),
                Provider::Cohere => Some("cohere"),
                Provider::Local => Some("local"),
                _ => None,
            };
            let url = base_url
                .or_else(|| key.and_then(openai_compat_url).map(str::to_string))
                .unwrap_or_default();
            BackendKind::OpenAiCompat(OpenAiCompatBackend::new(api_key, llm_config, url))
        }
    }
}

// ---------------------------------------------------------------------------
// Log callback type
// ---------------------------------------------------------------------------

pub type LogFn = Arc<dyn Fn(String) + Send + Sync>;

pub fn stdout_log() -> LogFn {
    Arc::new(|msg| eprintln!("{msg}"))
}

// ---------------------------------------------------------------------------
// Param structs
// ---------------------------------------------------------------------------

pub struct ToJsonParams {
    pub input: String,
    pub output: PathBuf,
    pub provider: Provider,
    pub api_key: String,
    pub model: String,
    pub quality: Quality,
    pub lang: Option<Language>,
    /// Country/regulatory-region override. `None` = infer from detected language.
    pub country: Option<SourceCountry>,
    pub base_url: Option<String>,
    pub enrich: bool,
    /// If true, run the validation-driven correction pass after primary LLM extraction.
    ///
    /// Fixes invalid GHS H/P-codes via a targeted second LLM call and corrects
    /// CAS check-digit errors deterministically (no extra API call).
    pub correct: bool,
    /// If true, rename the output file to the MHLW-recommended convention:
    /// `SDS_<IssueDate>_<ProductCode>.json` (with `_NNN` suffix on collision).
    pub use_suggested_filename: bool,
}

pub struct ToDocxParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// `None` follows the language of the input.
    pub lang: Option<Language>,
    pub template: Option<PathBuf>,
}

pub struct ToHtmlParams {
    pub input: PathBuf,
    pub output: PathBuf,
    pub lang: Language,
}

pub struct ToPdfParams {
    pub input: PathBuf,
    pub output: PathBuf,
    pub lang: Language,
}

/// Output format for the `render` command — shared by the CLI, the deprecated
/// `to-docx`/`to-html`/`to-pdf` aliases, and the GUI's Render tab, so all three
/// dispatch through the exact same [`run_to_docx`]/[`run_to_html`]/[`run_to_pdf`].
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum RenderFormat {
    Docx,
    Html,
    Pdf,
    Markdown,
    Text,
    Xlsx,
}

impl RenderFormat {
    pub fn extension(self) -> &'static str {
        match self {
            RenderFormat::Docx => "docx",
            RenderFormat::Html => "html",
            RenderFormat::Pdf => "pdf",
            RenderFormat::Markdown => "md",
            RenderFormat::Text => "txt",
            RenderFormat::Xlsx => "xlsx",
        }
    }
}

pub struct RenderParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// `None` is Japanese, except that DOCX follows the language of the input.
    pub lang: Option<Language>,
    pub format: RenderFormat,
    /// Only meaningful when `format == RenderFormat::Docx`.
    pub template: Option<PathBuf>,
}

// ---------------------------------------------------------------------------
// Task runners — shared by CLI and GUI
// ---------------------------------------------------------------------------

/// `--lang` when given, otherwise detected from the input.
async fn detect_source_language(
    params: &ToJsonParams,
    is_url: bool,
    log: &LogFn,
) -> Option<Language> {
    // Auto-detect source language when not specified by the user.
    if params.lang.is_some() {
        params.lang
    } else {
        let detected = if is_url {
            detect_language_from_url(&params.input).await.ok()
        } else {
            detect_language_from_file(Path::new(&params.input))
                .await
                .ok()
        };
        if let Some(lang) = detected {
            log(format!(
                "Detected language: {} — pass --lang to override",
                lang.name_en()
            ));
        }
        detected
    }
}

async fn convert_input(
    params: &ToJsonParams,
    is_url: bool,
    backend: &BackendKind,
    convert_config: &ConvertConfig,
    source_language: Option<Language>,
    log: &LogFn,
) -> anyhow::Result<(SdsRoot, ConversionReport)> {
    // language_auto_detected: track whether the user specified --lang or we inferred it.
    let user_specified_lang = params.lang.is_some();

    Ok(if is_url {
        // URL: no structured report yet — build one from warnings.
        let (sds, warnings) = convert_url_to_json(&params.input, backend, convert_config)
            .await
            .map_err(anyhow::Error::from)?;
        let eff_lang = source_language.unwrap_or_default();
        let report = ConversionReport::from_sds(&sds, eff_lang, !user_specified_lang, warnings);
        (sds, report)
    } else {
        match convert_to_json_with_report(Path::new(&params.input), backend, convert_config).await {
            Ok(pair) => pair,
            Err(SdsError::ImageOnlyPdf(_)) if params.provider == Provider::Anthropic => {
                log("PDF appears image-only — retrying with Claude vision OCR...".to_string());
                let vision_config = LlmConfig {
                    model: params.model.clone(),
                    max_tokens: params.quality.max_tokens(),
                };
                // For image-only PDFs the text-based language detection may be wrong.
                // Use only the user-specified language, or None for auto-detect from image.
                let vision_convert_config = ConvertConfig {
                    source_language: params.lang,
                    source_country: params.country,
                    output_language: Language::default(),
                    max_chars: params.quality.max_chars(),
                    correction: None,
                };
                let (sds, warnings) = convert_pdf_to_json_vision(
                    Path::new(&params.input),
                    &params.api_key,
                    &vision_config,
                    &vision_convert_config,
                )
                .await
                .context("vision OCR failed")?;
                let eff_lang = params.lang.unwrap_or_default();
                let report =
                    ConversionReport::from_sds(&sds, eff_lang, !user_specified_lang, warnings);
                (sds, report)
            }
            Err(e) => return Err(e.into()),
        }
    })
}

fn write_report(report: &ConversionReport, final_output: &Path, log: &LogFn) {
    // Write <stem>_report.json alongside the output JSON.
    let report_path = report_path_for(final_output);
    match serde_json::to_string_pretty(&report) {
        Ok(report_json) => {
            if let Err(e) = std::fs::write(&report_path, report_json) {
                log(format!("WARN: could not write report: {e}"));
            } else {
                // Summarise key report fields for the operator.
                log(format!(
                    "Report: {} populated, {} empty section(s) — see {}",
                    report.populated_sections.len(),
                    report.empty_sections.len(),
                    report_path.display()
                ));
                if !report.empty_sections.is_empty() {
                    log(format!(
                        "Empty sections: {}",
                        report.empty_sections.join(", ")
                    ));
                }
            }
        }
        Err(e) => log(format!("WARN: could not serialise report: {e}")),
    }
}

fn write_compliance_diff(
    report: &ConversionReport,
    country: Option<SourceCountry>,
    final_output: &Path,
    log: &LogFn,
) {
    // Write <stem>_compliance_<country>.json only when --country was explicitly set.
    if let (Some(diff), Some(country)) = (&report.compliance_diff, country) {
        let slug = country.slug();
        let stem = final_output
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("output");
        let dir = final_output.parent().unwrap_or(Path::new("."));
        let compliance_path = dir.join(format!("{stem}_compliance_{slug}.json"));
        match serde_json::to_string_pretty(diff) {
            Ok(json) => {
                if let Err(e) = std::fs::write(&compliance_path, json) {
                    log(format!("WARN: could not write compliance report: {e}"));
                } else {
                    log(format!(
                        "Compliance diff: {} gap(s) — see {}",
                        diff.gap_count,
                        compliance_path.display()
                    ));
                }
            }
            Err(e) => log(format!("WARN: could not serialise compliance report: {e}")),
        }
    }
}

pub async fn run_to_json(params: ToJsonParams, log: LogFn) -> anyhow::Result<()> {
    let llm_config = LlmConfig {
        model: params.model.clone(),
        max_tokens: params.quality.max_tokens(),
    };
    let is_url = params.input.starts_with("http://") || params.input.starts_with("https://");

    let source_language = detect_source_language(&params, is_url, &log).await;

    let convert_config = ConvertConfig {
        source_language,
        source_country: params.country,
        output_language: Language::default(),
        max_chars: params.quality.max_chars(),
        correction: if params.correct {
            Some(CorrectionConfig::default())
        } else {
            None
        },
    };
    let backend = Arc::new(build_backend(
        params.provider,
        params.api_key.clone(),
        llm_config,
        params.base_url.clone(),
    ));

    log(format!("Extracting text from {} ...", params.input));

    let (sds, report) = convert_input(
        &params,
        is_url,
        &backend,
        &convert_config,
        source_language,
        &log,
    )
    .await?;
    for w in &report.warnings {
        log(format!("WARN: {w}"));
    }
    if params.enrich {
        let client = reqwest::Client::builder()
            .timeout(std::time::Duration::from_secs(30))
            .build()?;
        for w in &enrich_composition(&sds, &client).await {
            log(format!("CAS: {w}"));
        }
    }
    // Prune empty/null fields per MHLW §3.3 before writing.
    let json_val = serde_json::to_value(&sds)?;
    let json_val = prune_empty_fields(json_val);
    let json_str = serde_json::to_string_pretty(&json_val)?;
    std::fs::write(&params.output, json_str)
        .with_context(|| format!("writing {}", params.output.display()))?;

    // Optionally rename to the MHLW-recommended filename (§2.1.2).
    let final_output = if params.use_suggested_filename {
        let dir = params.output.parent().unwrap_or(Path::new("."));
        let base = suggested_filename(&sds);
        let candidate = resolve_unique_suggested_path(dir, &base, &params.output);
        if candidate != params.output {
            // On Windows the placeholder must be removed before rename
            #[cfg(windows)]
            let _ = std::fs::remove_file(&candidate);
            std::fs::rename(&params.output, &candidate)
                .with_context(|| format!("rename to {}", candidate.display()))?;
        }
        candidate
    } else {
        params.output.clone()
    };
    log(format!("Saved JSON to {}", final_output.display()));

    write_report(&report, &final_output, &log);
    write_compliance_diff(&report, params.country, &final_output, &log);

    Ok(())
}

pub async fn run_to_docx(params: ToDocxParams, log: LogFn) -> anyhow::Result<()> {
    let input = params.input.clone();
    let output = params.output.clone();
    let template = params.template.clone();
    let explicit_lang = params.lang;

    tokio::task::spawn_blocking(move || -> anyhow::Result<()> {
        check_json_file_size(&input)?;
        let json = std::fs::read_to_string(&input)
            .with_context(|| format!("reading {}", input.display()))?;
        let sds: SdsRoot = serde_json::from_str(&json)?;

        let lang = explicit_lang.unwrap_or_else(|| {
            let detected = detect_language(&json);
            if detected != Language::default() {
                tracing::info!(
                    "to-docx: auto-detected language {:?} from JSON content",
                    detected
                );
            }
            detected
        });

        let config = ConvertConfig {
            source_language: None,
            output_language: lang,
            ..Default::default()
        };
        if let Some(tmpl) = template {
            convert_from_template(&sds, &tmpl, &output)?;
        } else {
            convert_from_json(&sds, &output, &config)?;
        }
        Ok(())
    })
    .await
    .unwrap_or_else(|e| Err(anyhow::anyhow!("task panicked: {e}")))?;

    log(format!("Saved DOCX to {}", params.output.display()));
    Ok(())
}

pub async fn run_to_html(params: ToHtmlParams, log: LogFn) -> anyhow::Result<()> {
    use chemilva_mhlw::converter::html::render_html;

    let input = params.input.clone();
    let output = params.output.clone();
    let lang = params.lang;

    tokio::task::spawn_blocking(move || -> anyhow::Result<()> {
        check_json_file_size(&input)?;
        let json = std::fs::read_to_string(&input)
            .with_context(|| format!("reading {}", input.display()))?;
        let sds: SdsRoot = serde_json::from_str(&json)?;
        let html = render_html(&sds, lang)?;
        std::fs::write(&output, html).with_context(|| format!("writing {}", output.display()))?;
        Ok(())
    })
    .await
    .unwrap_or_else(|e| Err(anyhow::anyhow!("task panicked: {e}")))?;

    log(format!("Saved HTML to {}", params.output.display()));
    Ok(())
}

pub async fn run_validate(input: PathBuf, log: LogFn) -> anyhow::Result<Vec<Finding>> {
    let findings = tokio::task::spawn_blocking(move || -> anyhow::Result<Vec<Finding>> {
        check_json_file_size(&input)?;
        let raw = std::fs::read_to_string(&input)
            .with_context(|| format!("reading {}", input.display()))?;
        let sds: SdsRoot = serde_json::from_str(&raw)?;
        Ok(validate_typed(&sds))
    })
    .await
    .unwrap_or_else(|e| Err(anyhow::anyhow!("task panicked: {e}")))?;

    if findings.is_empty() {
        log("OK: no issues found".to_string());
    } else {
        for f in &findings {
            log(format!("WARN: {f}"));
        }
    }
    Ok(findings)
}

pub async fn run_to_pdf(params: ToPdfParams, log: LogFn) -> anyhow::Result<()> {
    let input = params.input.clone();
    let output = params.output.clone();
    let lang = params.lang;

    tokio::task::spawn_blocking(move || -> anyhow::Result<()> {
        check_json_file_size(&input)?;
        let json = std::fs::read_to_string(&input)
            .with_context(|| format!("reading {}", input.display()))?;
        let sds: SdsRoot = serde_json::from_str(&json)?;
        let bytes =
            chemilva_mhlw::converter::render_pdf(&sds, lang).map_err(|e| anyhow::anyhow!("{e}"))?;
        std::fs::write(&output, bytes).with_context(|| format!("writing {}", output.display()))
    })
    .await
    .unwrap_or_else(|e| Err(anyhow::anyhow!("task panicked: {e}")))?;

    log(format!("Saved PDF to {}", params.output.display()));
    Ok(())
}

/// Canonical entry point for `sdsforge render --to <format>`. The deprecated
/// `to-docx`/`to-html`/`to-pdf` CLI aliases and the GUI's Render tab all call
/// through here too (or directly through the same [`run_to_docx`] /
/// [`run_to_html`] / [`run_to_pdf`] functions this dispatches to) — there is
/// exactly one implementation per format, never a copy per entry point.
pub async fn run_render(params: RenderParams, log: LogFn) -> anyhow::Result<()> {
    match params.format {
        RenderFormat::Docx => {
            run_to_docx(
                ToDocxParams {
                    input: params.input,
                    output: params.output,
                    lang: params.lang,
                    template: params.template,
                },
                log,
            )
            .await
        }
        RenderFormat::Html => {
            run_to_html(
                ToHtmlParams {
                    input: params.input,
                    output: params.output,
                    lang: params.lang.unwrap_or_default(),
                },
                log,
            )
            .await
        }
        RenderFormat::Pdf => {
            run_to_pdf(
                ToPdfParams {
                    input: params.input,
                    output: params.output,
                    lang: params.lang.unwrap_or_default(),
                },
                log,
            )
            .await
        }
        format @ (RenderFormat::Markdown | RenderFormat::Text | RenderFormat::Xlsx) => {
            let output = params.output.clone();
            tokio::task::spawn_blocking(move || {
                let lang = params.lang.unwrap_or_default();
                export_file(&params.input, &params.output, lang, format)
            })
            .await
            .unwrap_or_else(|e| Err(anyhow::anyhow!("task panicked: {e}")))?;
            log(format!(
                "Saved {} to {}",
                format.extension().to_uppercase(),
                output.display()
            ));
            Ok(())
        }
    }
}

/// Write an SDS JSON file as Markdown, plain text or XLSX.
pub fn export_file(
    input: &Path,
    output: &Path,
    lang: Language,
    format: RenderFormat,
) -> anyhow::Result<()> {
    use chemilva_mhlw::converter::{render_markdown, render_text, render_xlsx};

    check_json_file_size(input)?;
    let json =
        std::fs::read_to_string(input).with_context(|| format!("reading {}", input.display()))?;
    let sds: SdsRoot = serde_json::from_str(&json)?;
    let bytes = match format {
        RenderFormat::Markdown => render_markdown(&sds, lang)?.into_bytes(),
        RenderFormat::Text => render_text(&sds, lang)?.into_bytes(),
        RenderFormat::Xlsx => render_xlsx(&sds, lang)?,
        other => anyhow::bail!("{} is not an export format", other.extension()),
    };
    std::fs::write(output, bytes).with_context(|| format!("writing {}", output.display()))
}

// ---------------------------------------------------------------------------
// generate
// ---------------------------------------------------------------------------

pub struct GenerateParams {
    pub input: PathBuf,
    pub output_dir: PathBuf,
    /// Resolve CAS numbers through PubChem and normalize returned
    /// structures. Only CAS numbers are ever sent -- see `run_generate`.
    pub enrich: bool,
    /// Permit replacing existing generation artifacts.
    pub force: bool,
}

/// What `run_generate` produced, for the CLI boundary to decide exit
/// behavior on. Never contains artifact bodies -- those are already on
/// disk; stdout/exit-code decisions never need the JSON/Markdown content.
pub struct GenerateOutcome {
    pub release_status: ReleaseStatus,
    pub blocking_findings_count: usize,
    pub unresolved_count: usize,
}

pub struct GenerationOutputPaths {
    pub official_sds: PathBuf,
    pub generation_report: PathBuf,
    pub review_report: PathBuf,
}

/// Writes the three generation artifacts to `output_dir`, best-effort
/// atomically: all three strings are already serialized by the caller, so
/// by the time this function runs the only thing that can fail *after* a
/// partial write is the filesystem itself. Without `force`, fails before
/// touching the filesystem at all if any target already exists. Temp files
/// are created in `output_dir` itself (same filesystem as the final paths,
/// required for an atomic rename) and are cleaned up automatically on any
/// early return -- `NamedTempFile` deletes its underlying file on drop
/// unless `persist()` succeeded.
///
/// True cross-file transactional atomicity isn't available on ordinary
/// filesystems -- if the process is killed between two `persist()` calls,
/// one or two of the three final files can end up written while the rest
/// are not. What this function guarantees is that failure can only happen
/// at that last, near-instantaneous rename step, never partway through
/// serializing or writing content.
pub fn write_generation_artifacts(
    output_dir: &Path,
    artifacts: &GenerationArtifacts,
    force: bool,
) -> anyhow::Result<GenerationOutputPaths> {
    use std::io::Write as _;

    let official_sds = output_dir.join("official_sds.json");
    let generation_report = output_dir.join("generation_report.json");
    let review_report = output_dir.join("review_report.md");

    if !force {
        for path in [&official_sds, &generation_report, &review_report] {
            if path.exists() {
                anyhow::bail!(
                    "{} already exists; pass --force to overwrite generation artifacts",
                    path.display()
                );
            }
        }
    }

    std::fs::create_dir_all(output_dir)
        .with_context(|| format!("creating output directory {}", output_dir.display()))?;

    let write_temp = |contents: &str| -> anyhow::Result<tempfile::NamedTempFile> {
        let mut tmp = tempfile::NamedTempFile::new_in(output_dir)
            .with_context(|| format!("creating temp file in {}", output_dir.display()))?;
        tmp.write_all(contents.as_bytes())?;
        tmp.flush()?;
        Ok(tmp)
    };

    let sds_tmp = write_temp(&artifacts.official_sds_json)?;
    let report_tmp = write_temp(&artifacts.generation_report_json)?;
    let review_tmp = write_temp(&artifacts.review_report_markdown)?;

    sds_tmp
        .persist(&official_sds)
        .with_context(|| format!("writing {}", official_sds.display()))?;
    report_tmp
        .persist(&generation_report)
        .with_context(|| format!("writing {}", generation_report.display()))?;
    review_tmp
        .persist(&review_report)
        .with_context(|| format!("writing {}", review_report.display()))?;

    Ok(GenerationOutputPaths {
        official_sds,
        generation_report,
        review_report,
    })
}

/// Parses `input` (`.json`/`.yaml`/`.yml`), runs offline generation or
/// (with `--enrich`) the detailed PubChem/chematic path, merges in
/// `validate_product_input`'s findings (the caller's job per
/// `generate_from_resolved_input`'s own doc comment -- generation never
/// re-runs input validation itself), and writes all three artifacts.
///
/// Performs no network access unless `params.enrich` is set. When it is,
/// only the CAS numbers found in `input.components` are ever sent to
/// PubChem -- never the product name, concentrations, supplier, or
/// evidence data, and a privacy notice documenting that is printed to
/// stderr before any request is made.
pub async fn run_generate(params: GenerateParams, log: LogFn) -> anyhow::Result<GenerateOutcome> {
    let input_text = std::fs::read_to_string(&params.input)
        .with_context(|| format!("reading {}", params.input.display()))?;
    let extension = params
        .input
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    let product_input: ProductInput = match extension.as_str() {
        "json" => serde_json::from_str(&input_text)
            .with_context(|| format!("parsing {} as JSON", params.input.display()))?,
        "yaml" | "yml" => serde_norway::from_str(&input_text)
            .with_context(|| format!("parsing {} as YAML", params.input.display()))?,
        other => anyhow::bail!(
            "unsupported input extension '.{other}' for {} -- use .json, .yaml, or .yml",
            params.input.display()
        ),
    };

    let input_findings = validate_product_input(&product_input);

    let mut result = if params.enrich {
        eprintln!(
            "CAS enrichment enabled: CAS numbers will be queried against PubChem.\n\
             Product name, concentration, supplier, and evidence data are not transmitted."
        );
        let client = reqwest::Client::builder()
            .timeout(std::time::Duration::from_secs(30))
            .build()?;
        generate_with_detailed_enrichment(&product_input, &client, &UnavailableNormalizer).await
    } else {
        generate_from_resolved_input(&product_input, &std::collections::HashMap::new())
    };

    result.findings.splice(0..0, input_findings);
    result.evidence_summary = compute_evidence_summary(&result.provenance, &result.unresolved);
    result.release_status = compute_release_status(&result.unresolved, &result.findings);

    let artifacts = build_generation_artifacts(&result)?;
    let paths = write_generation_artifacts(&params.output_dir, &artifacts, params.force)?;
    let report = build_generation_report(&result);

    log(format!(
        "Generated SDS draft: {}",
        paths.official_sds.display()
    ));
    log(format!(
        "Generation report: {}",
        paths.generation_report.display()
    ));
    log(format!("Review report: {}", paths.review_report.display()));
    log(format!("Release status: {:?}", result.release_status));
    log(format!("Unresolved fields: {}", result.unresolved.len()));
    log(format!(
        "Blocking actions: {}",
        report.release_gate.required_actions.len()
    ));

    Ok(GenerateOutcome {
        release_status: result.release_status,
        blocking_findings_count: report.release_gate.blocking_findings.len(),
        unresolved_count: result.unresolved.len(),
    })
}

// ---------------------------------------------------------------------------
// assist (v1: Section 4 / first-aid measures, single supplier-SDS source)
// ---------------------------------------------------------------------------

pub struct AssistParams {
    pub source: PathBuf,
    pub output: PathBuf,
    pub provider: Provider,
    pub api_key: String,
    pub model: String,
    pub base_url: Option<String>,
}

/// Extracts Section 4 candidate values from one supplier SDS via LLM, then
/// validates every candidate deterministically before writing them out.
/// Never touches `official_sds.json`, generation artifacts, or any
/// `ProductInput` file -- writes exactly one `AssistRun` JSON to
/// `params.output` and nothing else.
///
/// Thin CLI wiring around `chemilva_mhlw::run_section4_assist`: this
/// function's own job is just building the concrete backend and doing file
/// I/O, so the actual prompt/validation logic stays testable in
/// `chemilva_mhlw` against a fake backend, with no network access required.
///
/// Fails closed: a malformed (non-JSON-array) LLM response is returned as
/// an error and no output file is written. An individual invalid candidate
/// (wrong section, unverifiable excerpt, forbidden field, ...) is instead
/// omitted with a warning recorded in the written `AssistRun`. Zero valid
/// candidates still produces a valid output file with an empty proposal
/// list.
pub async fn run_assist(params: AssistParams, log: LogFn) -> anyhow::Result<()> {
    let source_bytes = std::fs::read(&params.source)
        .with_context(|| format!("reading {}", params.source.display()))?;
    let source_sha256 = sha256_hex(&source_bytes);

    log(format!(
        "Extracting text from {} ...",
        params.source.display()
    ));
    let source_text = extract_text(&params.source)
        .await
        .map_err(|e| anyhow::anyhow!("{e}"))?;

    let llm_config = LlmConfig {
        model: params.model.clone(),
        max_tokens: 8_192,
    };
    let backend = build_backend(
        params.provider,
        params.api_key.clone(),
        llm_config,
        params.base_url.clone(),
    );

    eprintln!(
        "Assist: source text from {} will be sent to the {} API ({}) for Section 4 extraction.",
        params.source.display(),
        params.provider.name(),
        params.model
    );

    let run = chemilva_mhlw::run_section4_assist(
        &backend,
        &params.source.display().to_string(),
        &source_sha256,
        &source_text,
        params.provider.name(),
        &params.model,
    )
    .await
    .map_err(|e| anyhow::anyhow!("{e}"))?;

    let json = serde_json::to_string_pretty(&run)?;
    std::fs::write(&params.output, json)
        .with_context(|| format!("writing {}", params.output.display()))?;

    for w in &run.warnings {
        log(format!("WARN: {w}"));
    }
    log(format!(
        "Assist: {} proposal(s), {} warning(s) written to {}",
        run.proposals.len(),
        run.warnings.len(),
        params.output.display()
    ));

    Ok(())
}

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

pub const MAX_JSON_INPUT_BYTES: u64 = 100 * 1024 * 1024;

pub fn check_json_file_size(path: &Path) -> anyhow::Result<()> {
    let size = std::fs::metadata(path)
        .map_err(|e| anyhow::anyhow!("file stat failed for {}: {e}", path.display()))?
        .len();
    if size > MAX_JSON_INPUT_BYTES {
        anyhow::bail!(
            "input file too large ({} bytes, limit {} MB): {}",
            size,
            MAX_JSON_INPUT_BYTES / 1024 / 1024,
            path.display()
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// JSON post-processing helpers (MHLW §3.3)
// ---------------------------------------------------------------------------

/// Recursively remove empty strings, empty arrays, and empty objects from a
/// Returns the path for the conversion report file: `<stem>_report.json`.
///
/// Examples:
///   `output.json`          → `output_report.json`
///   `SDS_2024-01-01_X.json`→ `SDS_2024-01-01_X_report.json`
fn report_path_for(json_output: &Path) -> PathBuf {
    let stem = json_output
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("output");
    let dir = json_output.parent().unwrap_or(Path::new("."));
    dir.join(format!("{stem}_report.json"))
}

// ---------------------------------------------------------------------------
// Recommended filename helpers (MHLW §2.1.2)
// ---------------------------------------------------------------------------

/// Sanitize a string for use as a filename component.
/// Keeps alphanumerics and hyphens; replaces everything else with `_`.
/// Trims leading/trailing underscores.
fn sanitize_for_filename(s: &str) -> String {
    let raw: String = s
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    raw.trim_matches('_').to_string()
}

/// Generate the MHLW-recommended filename base (without extension or serial suffix).
///
/// Format: `SDS_<date>_<product_code>`
/// - `<date>`: `Datasheet.IssueDate` with `-` removed ("2024-03-31" → "20240331").
///   Falls back to today's date if absent.
/// - `<product_code>`: first element of `Identification.TradeProductIdentity.ProductNoUser`,
///   then `TradeNameEN`, then "NoCode".
pub fn suggested_filename(sds: &SdsRoot) -> String {
    let date = sds
        .datasheet
        .as_ref()
        .and_then(|d| d.issue_date.as_ref())
        .map(|d| d.replace('-', ""))
        .filter(|d| !d.is_empty())
        .unwrap_or_else(|| Local::now().format("%Y%m%d").to_string());

    let code = sds
        .identification
        .as_ref()
        .and_then(|id| id.trade_product_identity.as_ref())
        .and_then(|t| {
            t.product_no_user
                .as_ref()
                .and_then(|v| v.first())
                .cloned()
                .or_else(|| t.trade_name_en.clone())
        })
        .map(|s| sanitize_for_filename(&s))
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "NoCode".to_string());

    format!("SDS_{date}_{code}")
}

/// Resolve a unique output path under `dir` using the suggested base name.
/// Appends `_001`, `_002`, … when the base name is already taken.
/// Uses atomic create-new to claim the path, avoiding TOCTOU races.
fn resolve_unique_suggested_path(dir: &Path, base: &str, avoid: &Path) -> PathBuf {
    // Try base.json first (atomically)
    let candidate = dir.join(format!("{base}.json"));
    if candidate == avoid || try_claim_path(&candidate) {
        return candidate;
    }
    for n in 1u32..=9999 {
        let c = dir.join(format!("{base}_{n:03}.json"));
        if try_claim_path(&c) {
            return c;
        }
    }
    // Fallback: use timestamp to avoid collision
    dir.join(format!(
        "{base}_{}.json",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.subsec_nanos())
            .unwrap_or(0)
    ))
}

/// Atomically create a placeholder file to claim the path.
/// Returns true if the path was successfully claimed (or already owned by this process
/// as a zero-byte file). Caller should overwrite with actual content.
fn try_claim_path(path: &Path) -> bool {
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .is_ok()
}

pub fn collect_files(dir: &Path, extensions: &[&str]) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = WalkDir::new(dir)
        .into_iter()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_type().is_file())
        .map(|e| e.into_path())
        .filter(|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .map(|e| extensions.iter().any(|x| x.eq_ignore_ascii_case(e)))
                .unwrap_or(false)
        })
        .collect();
    files.sort();
    files
}

/// Every readable document under `dir`, each with the stem of its output files.
///
/// Stems are unique, so that `a.pdf` and `a.txt` do not overwrite each other's
/// results. The formats of earlier releases keep the plain stem.
pub fn collect_documents(dir: &Path) -> Vec<(PathBuf, String)> {
    name_documents(collect_files(dir, chemilva_mhlw::SUPPORTED_EXTENSIONS))
}

fn name_documents(mut files: Vec<PathBuf>) -> Vec<(PathBuf, String)> {
    let extension = |p: &Path| {
        p.extension()
            .and_then(|e| e.to_str())
            .unwrap_or_default()
            .to_ascii_lowercase()
    };
    // Name in order of priority; the result keeps the path order.
    files.sort();
    let mut order: Vec<usize> = (0..files.len()).collect();
    order
        .sort_by_key(|&i| !["pdf", "docx", "xlsx", "xls"].contains(&extension(&files[i]).as_str()));
    let mut used = std::collections::HashSet::new();
    let mut names = vec![None; files.len()];
    for i in order {
        let Some(stem) = files[i].file_stem().and_then(|s| s.to_str()) else {
            continue;
        };
        let mut name = stem.to_string();
        let mut number = 1;
        while !used.insert(name.to_lowercase()) {
            number += 1;
            name = match number {
                2 => format!("{stem}_{}", extension(&files[i])),
                _ => format!("{stem}_{}_{number}", extension(&files[i])),
            };
        }
        names[i] = Some(name);
    }
    files
        .into_iter()
        .zip(names)
        .filter_map(|(path, name)| Some((path, name?)))
        .collect()
}

#[cfg(test)]
mod name_documents_tests {
    use super::*;

    #[test]
    fn stems_stay_unique_and_earlier_formats_keep_theirs() {
        let files = ["d/a.csv", "d/a.pdf", "d/sub/a.csv", "d/b.md"];
        let names: Vec<String> = name_documents(files.iter().map(PathBuf::from).collect())
            .into_iter()
            .map(|(_, name)| name)
            .collect();
        assert_eq!(names, ["a_csv", "a", "b", "a_csv_3"]);
    }
}

// Unix-only: makes the output directory non-writable so
// `NamedTempFile::new_in` inside `write_generation_artifacts` fails before
// any of the three `persist()` calls -- no fault-injection abstraction
// needed, this exercises the real function against a real adversarial
// directory. Windows ACLs don't map onto a simple `chmod`-style
// non-writable directory the same way, so this is skipped there rather
// than faked.
#[cfg(all(test, unix))]
mod write_generation_artifacts_failure_tests {
    use super::*;
    use std::collections::BTreeSet;
    use std::os::unix::fs::PermissionsExt;

    #[test]
    fn failure_before_first_persist_leaves_existing_artifacts_and_temp_files_untouched() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = dir.path().join("out");
        std::fs::create_dir_all(&out_dir).unwrap();

        std::fs::write(out_dir.join("official_sds.json"), b"OLD-SDS").unwrap();
        std::fs::write(out_dir.join("generation_report.json"), b"OLD-REPORT").unwrap();
        std::fs::write(out_dir.join("review_report.md"), b"OLD-REVIEW").unwrap();

        let original_perms = std::fs::metadata(&out_dir).unwrap().permissions();
        let mut readonly = original_perms.clone();
        readonly.set_mode(0o500); // read+execute, not writable
        std::fs::set_permissions(&out_dir, readonly).unwrap();

        let artifacts = GenerationArtifacts {
            official_sds_json: "NEW-SDS".into(),
            generation_report_json: "NEW-REPORT".into(),
            review_report_markdown: "NEW-REVIEW".into(),
        };
        let result = write_generation_artifacts(&out_dir, &artifacts, true);

        // Restore permissions before any assertion so tempdir cleanup can't
        // fail even if an assertion below panics.
        std::fs::set_permissions(&out_dir, original_perms).unwrap();

        assert!(result.is_err());
        assert_eq!(
            std::fs::read(out_dir.join("official_sds.json")).unwrap(),
            b"OLD-SDS"
        );
        assert_eq!(
            std::fs::read(out_dir.join("generation_report.json")).unwrap(),
            b"OLD-REPORT"
        );
        assert_eq!(
            std::fs::read(out_dir.join("review_report.md")).unwrap(),
            b"OLD-REVIEW"
        );

        let entries: BTreeSet<String> = std::fs::read_dir(&out_dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        let expected: BTreeSet<String> = [
            "official_sds.json",
            "generation_report.json",
            "review_report.md",
        ]
        .into_iter()
        .map(String::from)
        .collect();
        assert_eq!(entries, expected);
    }
}
