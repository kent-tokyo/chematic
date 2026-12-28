//! `eval-corpus`: convert a folder of SDS files and score the results.
//! Ported from `sdsforge`; the progress bar became one line per file.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use chemilva_mhlw::converter::ConversionReport;
use chemilva_mhlw::{Language, SourceCountry, extract_text_limited};
use futures::stream::{self, StreamExt};

use super::evidence::{Evidence, EvidenceCoverage, extract_evidence, match_evidence};
use super::tasks::{self, LogFn, Provider, Quality, ToJsonParams, collect_files};

/// Used when neither `--qc-script` nor `tools/quality_check.py` exists.
const BUNDLED_QC_SCRIPT: &str = include_str!("../../tools/quality_check.py");

pub struct EvalCorpusParams {
    pub input_dir: PathBuf,
    pub output_dir: PathBuf,
    pub provider: Provider,
    pub api_key: String,
    pub model: String,
    pub quality: Quality,
    pub lang: Option<Language>,
    pub country: Option<SourceCountry>,
    pub base_url: Option<String>,
    pub jobs: usize,
    pub correct: bool,
    pub enrich: bool,
    pub strict_mhlw: bool,
    pub max_files: Option<usize>,
    pub qc_script: Option<PathBuf>,
}

/// One row written to manifest.jsonl and causasv_features.csv.
#[derive(serde::Serialize, Default, Clone)]
struct EvalRecord {
    filename: String,
    file_type: String,
    file_size_kb: f64,
    text_length_chars: usize,
    extraction_time_ms: u64,
    source_language: String,
    detected_country: String,
    populated_section_count: usize,
    empty_section_count: usize,
    cas_count_in_source: usize,
    h_code_count_in_source: usize,
    p_code_count_in_source: usize,
    un_count_in_source: usize,
    cas_coverage: f32,
    h_code_coverage: f32,
    p_code_coverage: f32,
    un_coverage: f32,
    critical_count: usize,
    high_count: usize,
    medium_count: usize,
    overall_score: f32,
    grade: String,
    json_ok: bool,
    error: String,
}

struct Run {
    params: EvalCorpusParams,
    qc_script: PathBuf,
    log: LogFn,
}

pub async fn run_eval_corpus(params: EvalCorpusParams, log: LogFn) -> anyhow::Result<()> {
    let out = params.output_dir.clone();
    for sub in [
        "generated_json",
        "extracted_text",
        "validation_reports",
        "evidence_reports",
    ] {
        std::fs::create_dir_all(out.join(sub))?;
    }

    let extensions = ["pdf", "docx", "xlsx", "xls", "txt", "html", "htm"];
    let mut files = collect_files(&params.input_dir, &extensions);
    files.truncate(params.max_files.unwrap_or(usize::MAX));
    let total = files.len();
    if total == 0 {
        log(format!(
            "No SDS files found in {}",
            params.input_dir.display()
        ));
        return Ok(());
    }
    log(format!(
        "eval-corpus: {} files, {} workers",
        total, params.jobs
    ));

    let manifest = Mutex::new(File::create(out.join("manifest.jsonl"))?);
    let qc_script = resolve_qc_script(params.qc_script.as_deref(), &out)?;
    let jobs = params.jobs.max(1);
    let strict = params.strict_mhlw;
    let run = Arc::new(Run {
        params,
        qc_script,
        log: Arc::clone(&log),
    });

    let results: Vec<(EvalRecord, bool)> = stream::iter(files)
        .map(|path| {
            let run = Arc::clone(&run);
            let manifest = &manifest;
            async move {
                let result = evaluate(&run, &path).await?;
                if let Ok(line) = serde_json::to_string(&result.0) {
                    let _ = manifest.lock().map(|mut f| writeln!(f, "{line}"));
                }
                Some(result)
            }
        })
        .buffer_unordered(jobs)
        .filter_map(std::future::ready)
        .collect()
        .await;

    // Files that could not be read are in the manifest but not in the totals.
    let records: Vec<EvalRecord> = results
        .iter()
        .filter(|(_, evaluated)| *evaluated)
        .map(|(record, _)| record.clone())
        .collect();
    log(format!(
        "eval-corpus done: {} ok, {} failed",
        records.len(),
        results.len() - records.len()
    ));

    write_summary(&out, &records)?;
    write_failures_by_rule(&out)?;
    write_causasv_features(&out, &records)?;

    if strict
        && records
            .iter()
            .any(|r| r.critical_count > 0 || r.high_count > 0)
    {
        anyhow::bail!("strict-mhlw: HIGH/CRIT findings present in corpus");
    }
    Ok(())
}

fn resolve_qc_script(given: Option<&Path>, out: &Path) -> anyhow::Result<PathBuf> {
    if let Some(path) = given {
        return Ok(path.to_path_buf());
    }
    let local = PathBuf::from("tools/quality_check.py");
    if local.exists() {
        return Ok(local);
    }
    let bundled = out.join("quality_check.py");
    std::fs::write(&bundled, BUNDLED_QC_SCRIPT)?;
    Ok(bundled)
}

/// The record of one file, and whether it could be evaluated at all.
async fn evaluate(run: &Run, path: &Path) -> Option<(EvalRecord, bool)> {
    let stem = path.file_stem()?.to_str()?.to_string();
    (run.log)(format!("eval-corpus: {stem}"));
    let file_type = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("unknown")
        .to_lowercase();
    let file_size_kb = std::fs::metadata(path)
        .map(|m| m.len() as f64 / 1024.0)
        .unwrap_or(0.0);
    let failed = |error: String| EvalRecord {
        filename: stem.clone(),
        file_type: file_type.clone(),
        file_size_kb,
        grade: "D".into(),
        error,
        ..EvalRecord::default()
    };
    Some(match convert_and_score(run, path, &stem).await {
        Ok(record) => {
            let filename = path.file_name().and_then(|n| n.to_str());
            let record = EvalRecord {
                filename: filename.unwrap_or_default().to_string(),
                file_type,
                file_size_kb,
                ..record
            };
            (record, true)
        }
        Err(e) => {
            (run.log)(format!("[ERROR] {stem}: {e}"));
            (failed(e.to_string()), false)
        }
    })
}

async fn convert_and_score(run: &Run, path: &Path, stem: &str) -> anyhow::Result<EvalRecord> {
    let p = &run.params;
    let out = &p.output_dir;
    let started = std::time::Instant::now();
    let text = extract_text_limited(path, p.quality.max_chars())
        .await
        .map_err(|e| anyhow::anyhow!("extract: {e}"))?;
    let _ = std::fs::write(out.join(format!("extracted_text/{stem}.txt")), &text);

    let json_path = out.join(format!("generated_json/{stem}.json"));
    let converted = tasks::run_to_json(
        ToJsonParams {
            input: path.to_string_lossy().into_owned(),
            output: json_path.clone(),
            provider: p.provider,
            api_key: p.api_key.clone(),
            model: p.model.clone(),
            quality: p.quality,
            lang: p.lang,
            country: p.country,
            base_url: p.base_url.clone(),
            enrich: p.enrich,
            correct: p.correct,
            use_suggested_filename: false,
        },
        Arc::clone(&run.log),
    )
    .await;
    let mut record = EvalRecord {
        text_length_chars: text.chars().count(),
        extraction_time_ms: started.elapsed().as_millis() as u64,
        json_ok: converted.is_ok(),
        error: converted.err().map(|e| e.to_string()).unwrap_or_default(),
        ..EvalRecord::default()
    };
    add_report(&mut record, out, stem);
    add_evidence(&mut record, &text, &json_path, out, stem);
    add_findings(&mut record, run, &json_path, stem).await;
    Ok(record)
}

/// Language and section counts from the conversion report.
fn add_report(record: &mut EvalRecord, out: &Path, stem: &str) {
    let path = out.join(format!("generated_json/{stem}_report.json"));
    let report: Option<ConversionReport> = std::fs::read_to_string(path)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok());
    let Some(report) = report else { return };
    record.populated_section_count = report.populated_sections.len();
    record.empty_section_count = report.empty_sections.len();
    record.source_language = report.source_language;
    record.detected_country = report
        .compliance_diff
        .map(|d| d.target_country)
        .unwrap_or_default();
}

fn add_evidence(record: &mut EvalRecord, text: &str, json: &Path, out: &Path, stem: &str) {
    let evidence: Evidence = extract_evidence(text);
    let value = std::fs::read_to_string(json)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok())
        .unwrap_or(serde_json::Value::Null);
    let coverage: EvidenceCoverage = match_evidence(&evidence, &value);
    record.cas_count_in_source = evidence.cas.len();
    record.h_code_count_in_source = evidence.h_codes.len();
    record.p_code_count_in_source = evidence.p_codes.len();
    record.un_count_in_source = evidence.un_numbers.len();
    record.cas_coverage = coverage.cas;
    record.h_code_coverage = coverage.h_codes;
    record.p_code_coverage = coverage.p_codes;
    record.un_coverage = coverage.un_numbers;
    let report = serde_json::json!({
        "file": stem,
        "evidence": evidence,
        "coverage": coverage,
    });
    let _ = std::fs::write(
        out.join(format!("evidence_reports/{stem}_ev.json")),
        serde_json::to_string_pretty(&report).unwrap_or_default(),
    );
}

/// Findings of `quality_check.py`, and the score they give.
async fn add_findings(record: &mut EvalRecord, run: &Run, json: &Path, stem: &str) {
    // The script takes ja / en / zh-cn / zh-tw.
    let lang = match record.source_language.as_str() {
        "zh-CN" => "zh-cn",
        "zh-TW" => "zh-tw",
        "en" => "en",
        _ => "ja",
    };
    let lines = run_qc_script(&run.qc_script, json, lang, &run.log).await;
    let _ = std::fs::write(
        run.params
            .output_dir
            .join(format!("validation_reports/{stem}_qc.jsonl")),
        lines.join("\n"),
    );
    // The script ends with one summary line: {"crit": N, "high": N, "med": N, ...}.
    let summary = lines
        .iter()
        .rev()
        .find_map(|line| serde_json::from_str::<serde_json::Value>(line).ok());
    let count = |key: &str| {
        summary
            .as_ref()
            .and_then(|v| v.get(key)?.as_u64())
            .unwrap_or(0) as usize
    };
    record.critical_count = count("crit");
    record.high_count = count("high");
    record.medium_count = count("med");
    // Flat penalty: CRIT=-40, HIGH=-5, MED=-1, not below 0.
    let penalty = record.critical_count * 40 + record.high_count * 5 + record.medium_count;
    record.overall_score = (100.0 - penalty as f32).max(0.0);
    record.grade = grade(
        record.overall_score,
        record.critical_count,
        record.high_count,
    );
}

fn grade(score: f32, crit: usize, high: usize) -> String {
    let grade = match (crit, high) {
        (0, 0) if score >= 90.0 => "A",
        (0, 0..=3) if score >= 80.0 => "B",
        (0, 0..=10) if score >= 65.0 => "C",
        _ => "D",
    };
    grade.into()
}

async fn run_qc_script(script: &Path, json: &Path, lang: &str, log: &LogFn) -> Vec<String> {
    if !json.exists() {
        return Vec::new();
    }
    let mut command = std::process::Command::new("python3");
    command.arg(script).arg(json).arg(lang).arg("--jsonl");
    match tokio::task::spawn_blocking(move || command.output()).await {
        Ok(Ok(output)) => String::from_utf8_lossy(&output.stdout)
            .lines()
            .map(|l| l.trim().to_string())
            .filter(|l| !l.is_empty())
            .collect(),
        Ok(Err(e)) => {
            log(format!("WARN: quality_check.py spawn failed: {e}"));
            Vec::new()
        }
        Err(e) => {
            log(format!("WARN: quality_check.py task panicked: {e}"));
            Vec::new()
        }
    }
}

fn write_summary(out_dir: &Path, recs: &[EvalRecord]) -> anyhow::Result<()> {
    if recs.is_empty() {
        return Ok(());
    }
    let n = recs.len() as f32;
    let avg_score = recs.iter().map(|r| r.overall_score).sum::<f32>() / n;
    let total_crit = recs.iter().map(|r| r.critical_count).sum::<usize>();
    let total_high = recs.iter().map(|r| r.high_count).sum::<usize>();
    let total_med = recs.iter().map(|r| r.medium_count).sum::<usize>();
    let grade_counts = {
        let mut m = std::collections::HashMap::new();
        for r in recs {
            *m.entry(r.grade.as_str()).or_insert(0usize) += 1;
        }
        m
    };

    let summary = serde_json::json!({
        "total_files": recs.len(),
        "json_ok": recs.iter().filter(|r| r.json_ok).count(),
        "avg_score": avg_score,
        "grade_distribution": grade_counts,
        "total_critical": total_crit,
        "total_high": total_high,
        "total_medium": total_med,
        "avg_cas_coverage": recs.iter().map(|r| r.cas_coverage).sum::<f32>() / n,
        "avg_h_code_coverage": recs.iter().map(|r| r.h_code_coverage).sum::<f32>() / n,
    });
    std::fs::write(
        out_dir.join("summary.json"),
        serde_json::to_string_pretty(&summary)?,
    )?;

    // Markdown summary
    let grades_md = ["A", "B", "C", "D"]
        .iter()
        .map(|g| format!("{g}: {}", grade_counts.get(g).unwrap_or(&0)))
        .collect::<Vec<_>>()
        .join(" / ");
    let md = format!(
        "# eval-corpus summary\n\n\
         | Metric | Value |\n\
         |--------|-------|\n\
         | Files | {} |\n\
         | JSON ok | {} |\n\
         | Avg score | {:.1} |\n\
         | Grades | {grades_md} |\n\
         | CRIT | {total_crit} |\n\
         | HIGH | {total_high} |\n\
         | MED  | {total_med} |\n\
         | Avg CAS coverage | {:.0}% |\n\
         | Avg H-code coverage | {:.0}% |\n",
        recs.len(),
        recs.iter().filter(|r| r.json_ok).count(),
        avg_score,
        recs.iter().map(|r| r.cas_coverage).sum::<f32>() / n * 100.0,
        recs.iter().map(|r| r.h_code_coverage).sum::<f32>() / n * 100.0,
    );
    std::fs::write(out_dir.join("summary.md"), md)?;
    Ok(())
}

fn write_failures_by_rule(out_dir: &Path) -> anyhow::Result<()> {
    let rule_map = count_rules(out_dir);

    let mut rows: Vec<(String, String, usize, usize)> = rule_map
        .into_iter()
        .map(|(rule, (level, count, files))| (rule, level, count, files.len()))
        .collect();
    rows.sort_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)));

    let mut f = std::fs::File::create(out_dir.join("failures_by_rule.csv"))?;
    writeln!(f, "rule_id,level,count,affected_files")?;
    for (rule, level, count, files) in &rows {
        writeln!(f, "{rule},{level},{count},{files}")?;
    }

    write_failures_by_section(out_dir, &rows)
}

fn write_failures_by_section(
    out_dir: &Path,
    rows: &[(String, String, usize, usize)],
) -> anyhow::Result<()> {
    // failures_by_section.csv
    let section_prefixes = [
        "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12", "S13", "S14",
        "S15", "S16",
    ];
    let mut f2 = std::fs::File::create(out_dir.join("failures_by_section.csv"))?;
    writeln!(f2, "section,total_failures,high_crit_failures")?;
    for sec in &section_prefixes {
        let total: usize = rows
            .iter()
            .filter(|(r, _, _, _)| r.starts_with(sec))
            .map(|(_, _, c, _)| c)
            .sum();
        let hc: usize = rows
            .iter()
            .filter(|(r, l, _, _)| r.starts_with(sec) && (l == "HIGH" || l == "CRIT"))
            .map(|(_, _, c, _)| c)
            .sum();
        writeln!(f2, "{sec},{total},{hc}")?;
    }
    Ok(())
}

fn write_causasv_features(out_dir: &Path, recs: &[EvalRecord]) -> anyhow::Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(out_dir.join("causasv_features.csv"))?;
    writeln!(
        f,
        "filename,file_type,file_size_kb,text_length_chars,extraction_time_ms,\
                 source_language,detected_country,populated_section_count,empty_section_count,\
                 cas_count_in_source,h_code_count_in_source,p_code_count_in_source,un_count_in_source,\
                 cas_coverage,h_code_coverage,p_code_coverage,un_coverage,\
                 critical_count,high_count,medium_count,overall_score,grade"
    )?;
    for r in recs {
        writeln!(
            f,
            "{},{},{:.1},{},{},{},{},{},{},{},{},{},{},{:.3},{:.3},{:.3},{:.3},{},{},{},{:.1},{}",
            r.filename,
            r.file_type,
            r.file_size_kb,
            r.text_length_chars,
            r.extraction_time_ms,
            r.source_language,
            r.detected_country,
            r.populated_section_count,
            r.empty_section_count,
            r.cas_count_in_source,
            r.h_code_count_in_source,
            r.p_code_count_in_source,
            r.un_count_in_source,
            r.cas_coverage,
            r.h_code_coverage,
            r.p_code_coverage,
            r.un_coverage,
            r.critical_count,
            r.high_count,
            r.medium_count,
            r.overall_score,
            r.grade,
        )?;
    }
    Ok(())
}

/// (level, findings, files) per rule of all `quality_check.py` reports.
fn count_rules(out_dir: &Path) -> HashMap<String, (String, usize, HashSet<String>)> {
    let qc_dir = out_dir.join("validation_reports");
    let mut rule_map: HashMap<String, (String, usize, HashSet<String>)> = Default::default();

    for entry in std::fs::read_dir(&qc_dir).into_iter().flatten().flatten() {
        let path = entry.path();
        if path.extension().and_then(|e| e.to_str()) != Some("jsonl") {
            continue;
        }
        let stem = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_string();
        let file_stem = stem.trim_end_matches("_qc").to_string();
        if let Ok(content) = std::fs::read_to_string(&path) {
            // quality_check.py --jsonl: the summary JSON is the last JSON-parseable line
            // It contains an "issues" array: [{"level": "HIGH", "rule": "...", "message": "..."}]
            let summary: Option<serde_json::Value> = content
                .lines()
                .filter_map(|l| serde_json::from_str(l).ok())
                .next_back();
            if let Some(v) = summary
                && let Some(issues) = v.get("issues").and_then(|i| i.as_array())
            {
                for issue in issues {
                    let rule = issue["rule"].as_str().unwrap_or("UNKNOWN").to_string();
                    let level = issue["level"].as_str().unwrap_or("?").to_string();
                    let e = rule_map
                        .entry(rule)
                        .or_insert_with(|| (level.clone(), 0, Default::default()));
                    e.1 += 1;
                    e.2.insert(file_stem.clone());
                }
            }
        }
    }
    rule_map
}
