use std::time::Duration;

use reqwest::Client;
use serde_json::Value;

use crate::country::SourceCountry;
use crate::error::SdsError;
use crate::language::Language;
use crate::schema::SdsRoot;

mod prompt;
mod repair;
use prompt::system_prompt;
pub(crate) use repair::strip_code_fences;
use repair::{
    fix_missing_commas, fix_stray_brackets, fix_unescaped_quotes, normalize_string_fields,
    repair_json,
};

// ---------------------------------------------------------------------------
// LlmBackend trait (stable async fn in trait since Rust 1.75)
// ---------------------------------------------------------------------------

/// Abstraction over LLM completion providers.
///
/// Implement this trait to use any LLM backend with `sdsforge-core`.
/// The library ships with [`AnthropicBackend`] and [`OpenAiCompatBackend`].
pub trait LlmBackend {
    /// Send a system + user message pair and return the raw text response.
    fn complete(
        &self,
        system: &str,
        user: &str,
    ) -> impl std::future::Future<Output = Result<String, SdsError>> + Send;
}

// ---------------------------------------------------------------------------
// Provider URL table
// ---------------------------------------------------------------------------

/// Returns the default base URL for well-known OpenAI-compatible providers.
///
/// Recognised names: `"openai"`, `"gemini"`, `"mistral"`, `"groq"`, `"cohere"`, `"local"`.
pub fn openai_compat_url(provider: &str) -> Option<&'static str> {
    match provider {
        "openai" => Some("https://api.openai.com/v1/chat/completions"),
        "gemini" => {
            Some("https://generativelanguage.googleapis.com/v1beta/openai/chat/completions")
        }
        "mistral" => Some("https://api.mistral.ai/v1/chat/completions"),
        "groq" => Some("https://api.groq.com/openai/v1/chat/completions"),
        "cohere" => Some("https://api.cohere.com/v2/chat"),
        "local" => Some("http://localhost:11434/v1/chat/completions"),
        _ => None,
    }
}

// ---------------------------------------------------------------------------
// Built-in Anthropic backend
// ---------------------------------------------------------------------------

const ANTHROPIC_API_URL: &str = "https://api.anthropic.com/v1/messages";
const ANTHROPIC_VERSION: &str = "2023-06-01";
const MAX_RETRIES: u32 = 3;

/// LLM completion configuration.
#[derive(Debug, Clone)]
pub struct LlmConfig {
    pub model: String,
    pub max_tokens: u32,
}

impl Default for LlmConfig {
    fn default() -> Self {
        Self {
            model: "claude-haiku-4-5-20251001".to_string(),
            max_tokens: 16_384,
        }
    }
}

/// Anthropic Claude API backend.
///
/// # Example
/// ```no_run
/// use chemilva_mhlw::converter::llm::{AnthropicBackend, LlmConfig};
/// let backend = AnthropicBackend::new("sk-ant-...", LlmConfig::default());
/// ```
pub struct AnthropicBackend {
    client: Client,
    api_key: String,
    config: LlmConfig,
}

impl AnthropicBackend {
    pub fn new(api_key: impl Into<String>, config: LlmConfig) -> Self {
        Self {
            client: Client::builder()
                .timeout(Duration::from_secs(120))
                .connect_timeout(Duration::from_secs(10))
                .build()
                .expect("reqwest client build"),
            api_key: api_key.into(),
            config,
        }
    }
}

impl LlmBackend for AnthropicBackend {
    async fn complete(&self, system: &str, user: &str) -> Result<String, SdsError> {
        // Structured system array enables prompt caching (cache_control: ephemeral).
        // temperature=0 eliminates stochastic section omissions.
        // Note: assistant prefill is intentionally omitted — newer Anthropic models
        // (claude-sonnet-4-x and above) reject requests that end with an assistant turn.
        let body = serde_json::json!({
            "model": self.config.model,
            "max_tokens": self.config.max_tokens,
            "temperature": 0,
            "system": [{
                "type": "text",
                "text": system,
                "cache_control": { "type": "ephemeral" }
            }],
            "messages": [
                {"role": "user", "content": user}
            ]
        });

        // For large outputs (max_tokens > 8192) request the extended output beta so
        // that Claude 3.7+ / Claude 4 models can produce up to 128 K tokens.
        let beta_header = if self.config.max_tokens > 8_192 {
            "extended-cache-ttl-2025-04-11,output-128k-2025-02-19"
        } else {
            "extended-cache-ttl-2025-04-11"
        };

        let response = send_with_retry(|| {
            self.client
                .post(ANTHROPIC_API_URL)
                .header("x-api-key", &self.api_key)
                .header("anthropic-version", ANTHROPIC_VERSION)
                .header("anthropic-beta", beta_header)
                .header("content-type", "application/json")
                .json(&body)
        })
        .await?;

        let resp: Value = response.json().await?;

        // Log stop_reason and output token usage for diagnostics.
        let stop_reason = resp["stop_reason"].as_str().unwrap_or("<none>");
        let out_tokens = resp["usage"]["output_tokens"].as_u64().unwrap_or(0);
        tracing::debug!(
            stop_reason,
            out_tokens,
            max_tokens = self.config.max_tokens,
            "Anthropic response"
        );

        // Warn when the model ran out of output tokens (stop_reason == "max_tokens").
        if stop_reason == "max_tokens" {
            tracing::warn!(
                "Anthropic API stop_reason=max_tokens — response truncated \
                 (used {out_tokens} of {} max_tokens). Consider using --quality max or splitting the document.",
                self.config.max_tokens
            );
        }

        let text = resp["content"][0]["text"]
            .as_str()
            .ok_or_else(|| SdsError::LlmParse("missing content[0].text".to_string()))?;

        Ok(text.to_string())
    }
}

// ---------------------------------------------------------------------------
// OpenAI-compatible backend (works with OpenAI GPT, Google Gemini, etc.)
// ---------------------------------------------------------------------------

/// Backend for any OpenAI-compatible chat completions API.
///
/// # Example — OpenAI GPT
/// ```no_run
/// use chemilva_mhlw::converter::llm::{OpenAiCompatBackend, LlmConfig};
/// let config = LlmConfig { model: "gpt-4o".into(), max_tokens: 16384 };
/// let backend = OpenAiCompatBackend::openai("sk-...", config);
/// ```
///
/// # Example — Google Gemini
/// ```no_run
/// use chemilva_mhlw::converter::llm::{OpenAiCompatBackend, LlmConfig};
/// let config = LlmConfig { model: "gemini-2.0-flash".into(), max_tokens: 16384 };
/// let backend = OpenAiCompatBackend::gemini("AIza...", config);
/// ```
pub struct OpenAiCompatBackend {
    client: Client,
    api_key: String,
    config: LlmConfig,
    base_url: String,
}

impl OpenAiCompatBackend {
    pub fn new(api_key: impl Into<String>, config: LlmConfig, base_url: impl Into<String>) -> Self {
        Self {
            client: Client::builder()
                .timeout(Duration::from_secs(120))
                .connect_timeout(Duration::from_secs(10))
                .build()
                .expect("reqwest client build"),
            api_key: api_key.into(),
            config,
            base_url: base_url.into(),
        }
    }

    /// OpenAI GPT backend (api.openai.com).
    pub fn openai(api_key: impl Into<String>, config: LlmConfig) -> Self {
        Self::new(
            api_key,
            config,
            "https://api.openai.com/v1/chat/completions",
        )
    }

    /// Google Gemini backend via OpenAI-compatible endpoint.
    pub fn gemini(api_key: impl Into<String>, config: LlmConfig) -> Self {
        Self::new(
            api_key,
            config,
            "https://generativelanguage.googleapis.com/v1beta/openai/chat/completions",
        )
    }
}

impl LlmBackend for OpenAiCompatBackend {
    async fn complete(&self, system: &str, user: &str) -> Result<String, SdsError> {
        let body = serde_json::json!({
            "model": self.config.model,
            "max_tokens": self.config.max_tokens,
            "temperature": 0,
            "messages": [
                {"role": "system", "content": system},
                {"role": "user", "content": user}
            ]
        });

        let response = send_with_retry(|| {
            self.client
                .post(&self.base_url)
                .header("Authorization", format!("Bearer {}", self.api_key))
                .header("content-type", "application/json")
                .json(&body)
        })
        .await?;

        let resp: Value = response.json().await?;
        let text = resp["choices"][0]["message"]["content"]
            .as_str()
            .ok_or_else(|| SdsError::LlmParse("missing choices[0].message.content".to_string()))?;

        Ok(strip_code_fences(text))
    }
}

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

/// POST with exponential-backoff retry on HTTP 429 / 529 (rate-limit) responses.
async fn send_with_retry(
    build: impl Fn() -> reqwest::RequestBuilder,
) -> Result<reqwest::Response, SdsError> {
    let mut attempt = 0u32;
    let response = loop {
        let r = build().send().await?;
        let status = r.status().as_u16();
        if (status == 429 || status == 529) && attempt < MAX_RETRIES {
            attempt += 1;
            let secs = 2_u64.pow(attempt);
            tracing::warn!("HTTP {status} (attempt {attempt}/{MAX_RETRIES}), retrying in {secs}s");
            tokio::time::sleep(Duration::from_secs(secs)).await;
        } else {
            break r;
        }
    };
    if !response.status().is_success() {
        let status = response.status().as_u16();
        let message = response
            .text()
            .await
            .unwrap_or_else(|e| format!("<body read error: {e}>"));
        return Err(SdsError::LlmApi { status, message });
    }
    Ok(response)
}

// Section groups for parallel extraction — splits output token load across two concurrent calls.
const GROUP_A: &[&str] = &[
    "Datasheet",
    "Identification",
    "HazardIdentification",
    "Composition",
    "FirstAidMeasures",
    "FireFightingMeasures",
    "AccidentalReleaseMeasures",
    "HandlingAndStorage",
    "ExposureControlPersonalProtection",
];
const GROUP_B: &[&str] = &[
    "PhysicalChemicalProperties",
    "StabilityReactivity",
    "ToxicologicalInformation",
    "EcologicalInformation",
    "DisposalConsiderations",
    "TransportInformation",
    "RegulatoryInformation",
    "OtherInformation",
];

/// Merge two `SdsRoot` values by taking the first non-`None` for each field.
fn merge_sds(a: SdsRoot, b: SdsRoot) -> SdsRoot {
    SdsRoot {
        datasheet: a.datasheet.or(b.datasheet),
        identification: a.identification.or(b.identification),
        hazard_identification: a.hazard_identification.or(b.hazard_identification),
        composition: a.composition.or(b.composition),
        first_aid_measures: a.first_aid_measures.or(b.first_aid_measures),
        fire_fighting_measures: a.fire_fighting_measures.or(b.fire_fighting_measures),
        accidental_release_measures: a
            .accidental_release_measures
            .or(b.accidental_release_measures),
        handling_and_storage: a.handling_and_storage.or(b.handling_and_storage),
        exposure_control_personal_protection: a
            .exposure_control_personal_protection
            .or(b.exposure_control_personal_protection),
        physical_chemical_properties: a
            .physical_chemical_properties
            .or(b.physical_chemical_properties),
        stability_reactivity: a.stability_reactivity.or(b.stability_reactivity),
        toxicological_information: a.toxicological_information.or(b.toxicological_information),
        ecological_information: a.ecological_information.or(b.ecological_information),
        disposal_considerations: a.disposal_considerations.or(b.disposal_considerations),
        transport_information: a.transport_information.or(b.transport_information),
        regulatory_information: a.regulatory_information.or(b.regulatory_information),
        other_information: a.other_information.or(b.other_information),
    }
}

/// Enum-dispatch wrapper so callers can hold a heap-allocated `dyn`-free backend.
pub enum AnyBackend {
    Anthropic(AnthropicBackend),
    OpenAiCompat(OpenAiCompatBackend),
}

impl LlmBackend for AnyBackend {
    async fn complete(&self, system: &str, user: &str) -> Result<String, crate::error::SdsError> {
        match self {
            Self::Anthropic(b) => b.complete(system, user).await,
            Self::OpenAiCompat(b) => b.complete(system, user).await,
        }
    }
}

/// Build an [`AnyBackend`] from a provider name string, API key, and config.
///
/// Provider names: `"anthropic"`, `"openai"`, `"gemini"`, `"mistral"`, `"groq"`,
/// `"cohere"`, `"local"`. Anything else defaults to Anthropic.
pub fn build_any_backend(provider: &str, api_key: String, config: LlmConfig) -> AnyBackend {
    match provider {
        "gemini" => AnyBackend::OpenAiCompat(OpenAiCompatBackend::gemini(api_key, config)),
        p => match openai_compat_url(p) {
            Some(url) => {
                AnyBackend::OpenAiCompat(OpenAiCompatBackend::new(api_key, config, url.to_string()))
            }
            None => AnyBackend::Anthropic(AnthropicBackend::new(api_key, config)),
        },
    }
}

/// Extract SDS data from document text using the provided LLM backend.
///
/// Issues two parallel LLM calls (sections 1–9 and 10–16) to halve per-file latency,
/// then retries any sections skipped due to schema mismatch.
///
/// Returns `(SdsRoot, Vec<String>)` where the `Vec` lists any sections that could not
/// be extracted after all passes.
pub async fn extract_sds_from_text<B: LlmBackend + Sync>(
    backend: &B,
    text: &str,
    source_language: Option<Language>,
    source_country: Option<SourceCountry>,
) -> Result<(SdsRoot, Vec<String>), SdsError> {
    let system = system_prompt(false, source_language, source_country);

    let lang_prefix = match source_language {
        Some(l) => format!("This document is in {}. ", l.name_en()),
        None => String::new(),
    };

    let safe_text = text.replace("</document>", "</_document>");
    let user_a = format!(
        "{lang_prefix}Extract ONLY these sections: {}.\n\
         Output as JSON. Do not include any other sections.\n\n\
         <document>\n{safe_text}\n</document>",
        GROUP_A.join(", ")
    );
    let user_b = format!(
        "{lang_prefix}Extract ONLY these sections: {}.\n\
         Output as JSON. Do not include any other sections.\n\n\
         <document>\n{safe_text}\n</document>",
        GROUP_B.join(", ")
    );

    // Parallel extraction of both groups — each call generates ~half the output tokens.
    let (raw_a, raw_b) = tokio::join!(
        backend.complete(&system, &user_a),
        backend.complete(&system, &user_b),
    );

    let json_a = raw_a?;
    let json_b = raw_b?;
    tracing::trace!("Group A JSON:\n{json_a}");
    tracing::trace!("Group B JSON:\n{json_b}");

    let (sds_a, skipped_a) = lenient_deserialize(&json_a)?;
    let (sds_b, skipped_b) = lenient_deserialize(&json_b)?;
    let mut sds = merge_sds(sds_a, sds_b);
    let mut all_skipped = [skipped_a, skipped_b].concat();

    // Retry pass: re-request only the sections that had schema issues.
    if !all_skipped.is_empty() {
        let retry_keys: Vec<&str> = all_skipped.iter().map(String::as_str).collect();
        tracing::warn!(
            "Retrying {} skipped sections: {}",
            retry_keys.len(),
            retry_keys.join(", ")
        );
        let user_retry = format!(
            "{lang_prefix}Extract ONLY these sections (previous extraction had schema issues — \
             be especially precise about field types and nesting): {}.\n\
             Output as JSON.\n\n\
             <document>\n{safe_text}\n</document>",
            retry_keys.join(", ")
        );
        match backend.complete(&system, &user_retry).await {
            Ok(raw_retry) => {
                tracing::trace!("Retry JSON:\n{raw_retry}");
                match lenient_deserialize(&raw_retry) {
                    Ok((retry_sds, retry_skipped)) => {
                        sds = merge_sds(sds, retry_sds);
                        all_skipped = retry_skipped;
                    }
                    Err(e) => tracing::warn!("Retry JSON parse failed: {e}"),
                }
            }
            Err(e) => tracing::warn!("LLM retry call failed: {e}"),
        }
    }

    let warnings: Vec<String> = all_skipped
        .into_iter()
        .map(|k| format!("{k}: skipped (schema mismatch — check logs for details)"))
        .collect();

    Ok((sds, warnings))
}

/// Parses the model's JSON, repairing it step by step when it does not parse.
fn parse_repaired(json_str: &str) -> Result<Value, SdsError> {
    // Try parsing as-is first; then progressively more aggressive repair passes.
    //   Pass 1: as-is
    //   Pass 2: remove trailing commas and close unclosed braces/brackets
    //   Pass 3: fix unescaped quotes inside string values, then repair
    //   Pass 4: remove stray `]` in object context (LLM artifact: `"v"]` instead of `"v"`),
    //           then fix unescaped quotes, then repair
    //   Pass 5: insert missing commas between adjacent objects (`} {` → `},{`), then full repair
    let val: Value = serde_json::from_str(json_str)
        .or_else(|_| serde_json::from_str(&repair_json(json_str)))
        .or_else(|_| serde_json::from_str(&repair_json(&fix_unescaped_quotes(json_str))))
        .or_else(|_| {
            serde_json::from_str(&repair_json(&fix_unescaped_quotes(&fix_stray_brackets(
                json_str,
            ))))
        })
        .or_else(|_| {
            serde_json::from_str(&repair_json(&fix_unescaped_quotes(&fix_stray_brackets(
                &fix_missing_commas(json_str),
            ))))
        })
        .map_err(|e| {
            let preview: String = json_str.chars().take(500).collect();
            // Log a window around the error column for diagnosis.
            if let Some(col) = e.column().checked_sub(1) {
                let start = col.saturating_sub(120);
                let window: String = json_str.chars().skip(start).take(240).collect();
                tracing::warn!("JSON parse error near col {col}: ...{window}...");
            }
            SdsError::LlmParse(format!(
                "Invalid JSON: {e}\nRaw (first 500 chars): {preview}"
            ))
        })?;

    Ok(val)
}

fn unwrap_stacked_sections(obj: &mut serde_json::Map<String, Value>) {
    // Unwrap array-wrapped sections for struct-typed keys.
    //
    // Some LLMs return sections as JSON arrays instead of plain objects:
    //   "HazardIdentification": [{"Classification": {...}}]   →  {"Classification": {...}}
    //   "Identification":       [{"SupplierInformation": …}]  →  {"SupplierInformation": …}
    //
    // Worse, certain PDFs (e.g. zh-cn/cup) cause Haiku to return EVERY struct-typed section
    // as a 7-element array where element[0] is the correct data and elements[1..6] are the
    // same 7-section block repeated:
    //   "Identification":      [{Id data}, {HazardId data}, ..., {ExposureCtrl data}]  (7 items)
    //   "HazardIdentification":[{HazardId data}, {Composition data}, ...]              (7 items)
    //   ...each section gets an array starting with its own correct data
    //
    // Fix: for known struct-typed sections, take element[0] if it is an Object and discard
    // the rest. ToxicologicalInformation and EcologicalInformation are Vec<T> sections and
    // are excluded here (handled by vec_section! which wraps bare objects in arrays).
    const STRUCT_TYPED_SECTIONS: &[&str] = &[
        "Datasheet",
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
        "DisposalConsiderations",
        "TransportInformation",
        "RegulatoryInformation",
        "OtherInformation",
    ];
    for key in STRUCT_TYPED_SECTIONS {
        if let Some(v) = obj.get_mut(*key) {
            if let Value::Array(arr) = v {
                if !arr.is_empty() {
                    if let Some(Value::Object(_)) = arr.first() {
                        *v = arr.swap_remove(0); // take element[0], discard stacked duplicates
                    }
                }
            }
        }
    }
}

/// Deserialize LLM JSON output section-by-section, skipping sections with type errors.
///
/// Returns `(SdsRoot, Vec<String>)` where the Vec lists skipped section *key names*
/// (e.g. `["HandlingAndStorage"]`). The full serde error is written to the tracing log.
fn lenient_deserialize(json_str: &str) -> Result<(SdsRoot, Vec<String>), SdsError> {
    use crate::schema::*;
    use tracing::warn;

    // Strip code fences that some models add despite instructions.
    let json_str = &strip_code_fences(json_str);

    let mut val = parse_repaired(json_str)?;

    // Normalise fields the LLM sometimes returns as arrays instead of strings.
    normalize_string_fields(&mut val, false);

    let mut obj = match val {
        Value::Object(map) => map,
        _ => return Err(SdsError::LlmParse("LLM output is not a JSON object".into())),
    };

    unwrap_stacked_sections(&mut obj);

    let mut skipped: Vec<&'static str> = Vec::new();

    macro_rules! section {
        ($key:literal, $type:ty) => {
            obj.remove($key).and_then(|v| {
                let preview: String = v.to_string().chars().take(200).collect();
                serde_json::from_value::<$type>(v)
                    .map_err(|e| {
                        warn!(
                            "Section '{}' skipped (schema mismatch): {} | value preview: {}",
                            $key, e, preview
                        );
                        skipped.push($key);
                    })
                    .ok()
            })
        };
    }

    // Variant for Vec<T> sections (ToxicologicalInformation, EcologicalInformation).
    // Some LLMs return a plain object instead of a single-element array for these.
    // Wrapping the object in an array lets serde deserialize it as Vec<T>.
    macro_rules! vec_section {
        ($key:literal, $type:ty) => {
            obj.remove($key).and_then(|v| {
                let v = match v {
                    Value::Object(_) => Value::Array(vec![v]),
                    other => other,
                };
                let preview: String = v.to_string().chars().take(200).collect();
                serde_json::from_value::<$type>(v)
                    .map_err(|e| {
                        warn!(
                            "Section '{}' skipped (schema mismatch): {} | value preview: {}",
                            $key, e, preview
                        );
                        skipped.push($key);
                    })
                    .ok()
            })
        };
    }

    let sds = SdsRoot {
        datasheet: section!("Datasheet", Datasheet),
        identification: section!("Identification", Identification),
        hazard_identification: section!("HazardIdentification", HazardIdentification),
        composition: section!("Composition", Composition),
        first_aid_measures: section!("FirstAidMeasures", FirstAidMeasures),
        fire_fighting_measures: section!("FireFightingMeasures", FireFightingMeasures),
        accidental_release_measures: section!(
            "AccidentalReleaseMeasures",
            AccidentalReleaseMeasures
        ),
        handling_and_storage: section!("HandlingAndStorage", HandlingAndStorage),
        exposure_control_personal_protection: section!(
            "ExposureControlPersonalProtection",
            ExposureControlPersonalProtection
        ),
        physical_chemical_properties: section!(
            "PhysicalChemicalProperties",
            PhysicalChemicalProperties
        ),
        stability_reactivity: section!("StabilityReactivity", StabilityReactivity),
        toxicological_information: vec_section!(
            "ToxicologicalInformation",
            Vec<ToxicologicalInformation>
        ),
        ecological_information: vec_section!("EcologicalInformation", Vec<EcologicalInformation>),
        disposal_considerations: section!("DisposalConsiderations", DisposalConsiderations),
        transport_information: section!("TransportInformation", TransportInformation),
        regulatory_information: section!("RegulatoryInformation", RegulatoryInformation),
        other_information: section!("OtherInformation", OtherInformation),
    };

    Ok((sds, skipped.into_iter().map(str::to_string).collect()))
}

// ---------------------------------------------------------------------------
// PDF vision OCR (Anthropic native PDF document API)
// ---------------------------------------------------------------------------

const MAX_PDF_VISION_BYTES: usize = 32 * 1024 * 1024; // 32 MB limit for Anthropic PDF API

/// Send a single Anthropic vision request with a base64-encoded PDF and a section list.
async fn send_pdf_vision_request(
    client: &Client,
    api_key: &str,
    config: &LlmConfig,
    pdf_b64: &str,
    system: &str,
    sections: &[&str],
    lang_prefix: &str,
) -> Result<String, SdsError> {
    let user_text = format!(
        "{lang_prefix}Extract ONLY these sections: {}.\n\
         Output as JSON. Do not include any other sections.",
        sections.join(", ")
    );

    let body = serde_json::json!({
        "model": config.model,
        "max_tokens": config.max_tokens,
        "temperature": 0,
        "system": [{
            "type": "text",
            "text": system,
            "cache_control": { "type": "ephemeral" }
        }],
        "messages": [{
            "role": "user",
            "content": [
                {
                    "type": "document",
                    "source": {
                        "type": "base64",
                        "media_type": "application/pdf",
                        "data": pdf_b64
                    }
                },
                {
                    "type": "text",
                    "text": user_text
                }
            ]
        }]
    });

    let response = send_with_retry(|| {
        client
            .post(ANTHROPIC_API_URL)
            .header("x-api-key", api_key)
            .header("anthropic-version", ANTHROPIC_VERSION)
            .header(
                "anthropic-beta",
                "extended-cache-ttl-2025-04-11,pdfs-2024-09-25",
            )
            .header("content-type", "application/json")
            .json(&body)
    })
    .await?;

    let resp: Value = response.json().await?;
    let text = resp["content"][0]["text"]
        .as_str()
        .ok_or_else(|| SdsError::LlmParse("missing content[0].text".to_string()))?;

    Ok(text.to_string())
}

/// Extract SDS data from a PDF by sending the raw bytes to the Anthropic vision API.
///
/// Unlike [`extract_sds_from_text`], this bypasses text extraction entirely — the PDF is
/// base64-encoded and passed directly to the model as an Anthropic document content block.
/// This handles image-only (scanned) PDFs without requiring poppler or tesseract.
///
/// Size limit: 32 MB. Only works with Anthropic API keys and claude-* models.
pub async fn extract_sds_from_pdf_vision(
    api_key: &str,
    config: &LlmConfig,
    pdf_bytes: &[u8],
    source_language: Option<Language>,
    source_country: Option<SourceCountry>,
) -> Result<(SdsRoot, Vec<String>), SdsError> {
    if pdf_bytes.len() > MAX_PDF_VISION_BYTES {
        return Err(SdsError::Extract(format!(
            "PDF too large for vision OCR ({} bytes, limit 32 MB)",
            pdf_bytes.len()
        )));
    }

    use base64::Engine as _;
    let pdf_b64 = base64::engine::general_purpose::STANDARD.encode(pdf_bytes);

    let system = system_prompt(true, source_language, source_country);
    let lang_prefix = match source_language {
        Some(l) => format!("This document is in {}. ", l.name_en()),
        None => String::new(),
    };

    let client = Client::builder()
        .timeout(Duration::from_secs(180))
        .connect_timeout(Duration::from_secs(10))
        .build()
        .expect("reqwest client build");

    let (raw_a, raw_b) = tokio::join!(
        send_pdf_vision_request(
            &client,
            api_key,
            config,
            &pdf_b64,
            &system,
            GROUP_A,
            &lang_prefix
        ),
        send_pdf_vision_request(
            &client,
            api_key,
            config,
            &pdf_b64,
            &system,
            GROUP_B,
            &lang_prefix
        ),
    );

    let json_a = raw_a?;
    let json_b = raw_b?;
    tracing::trace!("Vision Group A JSON:\n{json_a}");
    tracing::trace!("Vision Group B JSON:\n{json_b}");

    let (sds_a, skipped_a) = lenient_deserialize(&json_a)?;
    let (sds_b, skipped_b) = lenient_deserialize(&json_b)?;
    let mut sds = merge_sds(sds_a, sds_b);
    let mut all_skipped = [skipped_a, skipped_b].concat();

    if !all_skipped.is_empty() {
        let retry_keys: Vec<&str> = all_skipped.iter().map(String::as_str).collect();
        tracing::warn!(
            "Vision retry: {} skipped sections: {}",
            retry_keys.len(),
            retry_keys.join(", ")
        );
        match send_pdf_vision_request(
            &client,
            api_key,
            config,
            &pdf_b64,
            &system,
            &retry_keys,
            &lang_prefix,
        )
        .await
        {
            Ok(raw_retry) => {
                tracing::trace!("Vision retry JSON:\n{raw_retry}");
                match lenient_deserialize(&raw_retry) {
                    Ok((retry_sds, retry_skipped)) => {
                        sds = merge_sds(sds, retry_sds);
                        all_skipped = retry_skipped;
                    }
                    Err(e) => tracing::warn!("Vision retry JSON parse failed: {e}"),
                }
            }
            Err(e) => tracing::warn!("Vision LLM retry call failed: {e}"),
        }
    }

    let warnings: Vec<String> = all_skipped
        .into_iter()
        .map(|k| format!("{k}: skipped (schema mismatch — check logs for details)"))
        .collect();

    Ok((sds, warnings))
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::prompt::MHLW_SCHEMA_HINT;
    use super::*;

    #[test]
    fn strip_fences_bare_json() {
        assert_eq!(strip_code_fences("{}"), "{}");
    }

    #[test]
    fn strip_fences_json_tag() {
        assert_eq!(strip_code_fences("```json\n{}\n```"), "{}");
    }

    #[test]
    fn strip_fences_plain_backticks() {
        assert_eq!(strip_code_fences("```\n{}\n```"), "{}");
    }

    #[test]
    fn strip_fences_no_fences() {
        let raw = r#"{"key": "value"}"#;
        assert_eq!(strip_code_fences(raw), raw);
    }

    #[test]
    fn strip_fences_whitespace_after_tag() {
        assert_eq!(strip_code_fences("```json  \n{}\n```"), "{}");
    }

    #[test]
    fn repair_trailing_comma_before_brace() {
        let input = r#"{"a": 1,}"#;
        let result = repair_json(input);
        serde_json::from_str::<serde_json::Value>(&result).expect("should be valid JSON");
    }

    #[test]
    fn repair_trailing_comma_before_bracket() {
        let input = r#"{"a": [1, 2,]}"#;
        let result = repair_json(input);
        serde_json::from_str::<serde_json::Value>(&result).expect("should be valid JSON");
    }

    #[test]
    fn repair_unclosed_object() {
        let input = r#"{"a": 1, "b": {"c": 2}"#;
        let result = repair_json(input);
        serde_json::from_str::<serde_json::Value>(&result).expect("should be valid JSON");
    }

    #[test]
    fn repair_already_valid_unchanged() {
        let input = r#"{"a": 1}"#;
        let result = repair_json(input);
        assert_eq!(result, input);
    }

    /// LLM sometimes emits `\\"text\\"` (double-backslash + quote) where it meant `\"text\"`.
    /// `\\` is a valid escaped backslash, making the following `"` an unescaped string terminator.
    /// `fix_unescaped_quotes` must handle this even when the second `"` is followed by `:`.
    #[test]
    fn fix_unescaped_quotes_double_backslash_colon() {
        // Simulates: "FullText": "UN \\"标准规定\\": UN 2924 ..."
        // In memory (raw chars): ... UN \\\"标准规定\\\": ...
        let input = "{\"FullText\": \"UN \\\\\"标准规定\\\\\": UN 2924\"}";
        let fixed = fix_unescaped_quotes(input);
        let v: serde_json::Value =
            serde_json::from_str(&fixed).expect("should be valid JSON after fix");
        let text = v["FullText"].as_str().expect("FullText is a string");
        assert!(text.contains("标准规定"), "content preserved: {text}");
        assert!(
            text.contains("UN 2924"),
            "content after colon preserved: {text}"
        );
    }

    /// Legitimate `\\"` at END of value (value is `path\`) must still close the string.
    #[test]
    fn fix_unescaped_quotes_double_backslash_at_value_end() {
        // "path": "C:\\path\\" — value is `C:\path\`
        let input = r#"{"path": "C:\\path\\"}"#;
        let fixed = fix_unescaped_quotes(input);
        let v: serde_json::Value = serde_json::from_str(&fixed).expect("should remain valid JSON");
        assert_eq!(v["path"].as_str().unwrap(), r"C:\path\");
    }

    /// Trailing comma inside a string value must be preserved.
    #[test]
    fn repair_json_preserves_string_with_trailing_comma_pattern() {
        // The value "ends here,}" contains characters that look like a trailing comma
        // followed by a closing brace — the blind replace would corrupt this.
        let input = r#"{"note": "ends here,}", "x": 1}"#;
        let result = repair_json(input);
        let v: serde_json::Value = serde_json::from_str(&result).expect("should be valid JSON");
        assert_eq!(v["note"], "ends here,}");
    }

    /// A genuine trailing comma before `}` must still be removed.
    #[test]
    fn repair_json_removes_trailing_comma_with_whitespace() {
        let input = "{\"a\": 1,\n  }";
        let result = repair_json(input);
        serde_json::from_str::<serde_json::Value>(&result).expect("should be valid JSON");
    }

    /// Nested trailing commas (e.g. from double-serialisation) are all removed.
    #[test]
    fn repair_json_nested_trailing_commas() {
        let input = r#"{"a": [1, 2,], "b": {"c": 3,},}"#;
        let result = repair_json(input);
        serde_json::from_str::<serde_json::Value>(&result).expect("should be valid JSON");
    }

    #[test]
    fn openai_compat_url_known_providers() {
        assert!(openai_compat_url("openai").is_some());
        assert!(openai_compat_url("gemini").is_some());
        assert!(openai_compat_url("mistral").is_some());
        assert!(openai_compat_url("groq").is_some());
        assert!(openai_compat_url("cohere").is_some());
        assert!(openai_compat_url("local").is_some());
        assert!(openai_compat_url("unknown").is_none());
    }

    /// LLM sometimes returns Colour/Odour as AdditionalInfo objects; normalise to string.
    #[test]
    fn normalize_colour_odour_from_additional_info_object() {
        let json = r#"{
            "PhysicalChemicalProperties": {
                "BasePhysicalChemicalProperties": {
                    "Colour": {"AdditionalInfo": {"FullText": ["データなし"]}},
                    "Odour": {"AdditionalInfo": {"FullText": ["無臭"]}},
                    "PhysicalState": "液体"
                }
            }
        }"#;
        let mut val: serde_json::Value = serde_json::from_str(json).unwrap();
        normalize_string_fields(&mut val, false);
        let base = &val["PhysicalChemicalProperties"]["BasePhysicalChemicalProperties"];
        assert_eq!(
            base["Colour"], "データなし",
            "Colour should be coerced to string"
        );
        assert_eq!(base["Odour"], "無臭", "Odour should be coerced to string");
        assert_eq!(
            base["PhysicalState"], "液体",
            "PhysicalState plain string is unchanged"
        );
    }

    /// CASno.FullText as bare string deserialises into Vec<String> via flex_vec_string_opt.
    #[test]
    fn casno_full_text_flex_deserialization() {
        use crate::schema::SubstanceIdentifiersSubstanceIdentityCASno;
        let json_str = r#"{"FullText": "1317-61-9"}"#;
        let cas: SubstanceIdentifiersSubstanceIdentityCASno =
            serde_json::from_str(json_str).expect("should deserialise bare string");
        assert_eq!(cas.full_text, Some(vec!["1317-61-9".to_string()]));

        let json_arr = r#"{"FullText": ["1317-61-9"]}"#;
        let cas2: SubstanceIdentifiersSubstanceIdentityCASno =
            serde_json::from_str(json_arr).expect("should deserialise array");
        assert_eq!(cas2.full_text, Some(vec!["1317-61-9".to_string()]));
    }

    /// MHLW_SCHEMA_HINT must contain valid JSON that deserialises into SdsRoot
    /// with the key sections populated.  This test catches structural mismatches
    /// between the prompt example and the generated.rs Rust struct definitions.
    #[test]
    fn mhlw_schema_hint_json_is_structurally_correct() {
        // Strip the prose preamble — JSON starts at the first '{'.
        let json_start = MHLW_SCHEMA_HINT
            .find('{')
            .expect("MHLW_SCHEMA_HINT must contain a JSON object");
        let json_str = &MHLW_SCHEMA_HINT[json_start..];

        let val: serde_json::Value =
            serde_json::from_str(json_str).expect("MHLW_SCHEMA_HINT JSON must be valid");

        let root: SdsRoot =
            serde_json::from_value(val).expect("MHLW_SCHEMA_HINT must deserialise into SdsRoot");

        // --- Identification --------------------------------------------------
        let id = root
            .identification
            .as_ref()
            .expect("Identification must be Some");
        let sup = id
            .supplier_information
            .as_ref()
            .expect("SupplierInformation must be Some");
        assert!(
            sup.fax.is_some(),
            "SupplierInformation.Fax must be present in schema hint"
        );
        assert!(
            id.use_and_use_advised_against.is_some(),
            "Identification.UseAndUseAdvisedAgainst must be present (not RecommendedUseAndRestrictions)"
        );

        // --- HazardIdentification.Classification ----------------------------
        let hi = root
            .hazard_identification
            .as_ref()
            .expect("HazardIdentification must be Some");
        let cls = hi
            .classification
            .as_ref()
            .expect("Classification must be Some");
        let phys = cls
            .physicochemical_effect
            .as_ref()
            .expect("Classification.PhysicochemicalEffect must be Some");
        assert!(
            phys.flammable_liquids.is_some(),
            "PhysicochemicalEffect.FlammableLiquids must be present"
        );
        let health = cls
            .health_effect
            .as_ref()
            .expect("Classification.HealthEffect must be Some");
        assert!(
            health.skin_corrosion_irritation.is_some(),
            "HealthEffect.SkinCorrosionIrritation must be present"
        );
        assert!(
            health.eye_damage_or_irritation.is_some(),
            "HealthEffect.EyeDamageOrIrritation must be present"
        );
        assert!(
            health.respiratory_sensitisation.is_some() || health.skin_sensitisation.is_some(),
            "HealthEffect must include RespiratorySensitisation or SkinSensitisation"
        );

        // --- ToxicologicalInformation ----------------------------------------
        let tox_list = root
            .toxicological_information
            .as_ref()
            .expect("ToxicologicalInformation must be Some");
        let tox = tox_list
            .first()
            .expect("ToxicologicalInformation must have at least one entry");
        // SpecificTargetOrganSE/RE must be SINGLE STRUCTS (not arrays) in ToxicologicalInformation
        assert!(
            tox.specific_target_organ_se.is_some(),
            "ToxicologicalInformation.SpecificTargetOrganSE must be present (as single struct)"
        );
        assert!(
            tox.specific_target_organ_re.is_some(),
            "ToxicologicalInformation.SpecificTargetOrganRE must be present (as single struct)"
        );
    }
}
