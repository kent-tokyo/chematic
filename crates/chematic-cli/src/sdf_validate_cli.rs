//! `chematic validate`: check every record of an SDF file, split accepted
//! and rejected records, and report why records were rejected.

use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::checkpoint_cli::{input_sha256, output_identity, write_checkpoint};
use chematic_mol::sdf_validate::{
    SdfCheckpoint, SdfIssue, SdfRecordStatus, SdfValidateOptions, SdfValidationSummary,
    SdfValidator, ValidatedSdfRecord, skip_decoded_bytes,
};

/// Arguments of `chematic validate`.
#[derive(clap::Args, Debug)]
pub(crate) struct ValidateArgs {
    /// SDF file to check (plain or gzip).
    input: PathBuf,
    /// Input compression: auto (gzip magic), plain or gzip.
    #[arg(long, default_value = "auto")]
    compression: String,
    /// Write a JSON summary report here.
    #[arg(long)]
    report: Option<PathBuf>,
    /// Write one line per record with issues here (`.csv` for CSV, otherwise JSON Lines).
    #[arg(long)]
    records: Option<PathBuf>,
    /// With --records: list every record, not only those with issues.
    #[arg(long)]
    all_records: bool,
    /// Write the exact source of accepted records here.
    #[arg(long)]
    accepted: Option<PathBuf>,
    /// Write the exact source of rejected records here.
    #[arg(long)]
    rejected: Option<PathBuf>,
    /// Only check that records parse (skip RDKit-style valence and kekulization checks).
    #[arg(long)]
    no_chemistry: bool,
    /// Largest record in bytes; longer records are rejected.
    #[arg(long, default_value_t = 16 << 20)]
    max_record_bytes: usize,
    /// Save progress here every --checkpoint-every records (and at the end).
    #[arg(long)]
    checkpoint: Option<PathBuf>,
    /// Records between checkpoints.
    #[arg(long, default_value_t = 10_000)]
    checkpoint_every: usize,
    /// Continue from --checkpoint: outputs are truncated to their sizes at
    /// that checkpoint and appended to. The input, the options and the output
    /// paths must be those of the interrupted run.
    #[arg(long)]
    resume: bool,
    /// Print progress to stderr.
    #[arg(long)]
    progress: bool,
    /// Print the summary as JSON instead of text.
    #[arg(long)]
    json: bool,
}

struct Outputs {
    accepted: Option<BufWriter<File>>,
    rejected: Option<BufWriter<File>>,
    records: Option<RecordSink>,
}

enum RecordSink {
    Jsonl(BufWriter<File>),
    Csv(Box<csv::Writer<BufWriter<File>>>),
}

/// Saved state for `--resume`.
#[derive(Debug, Default)]
struct Saved {
    checkpoint: SdfCheckpoint,
    summary: SdfValidationSummary,
    accepted_bytes: u64,
    rejected_bytes: u64,
    records_bytes: u64,
}

fn open_output(path: &Path, keep: Option<u64>) -> Result<File, String> {
    let err = |e: std::io::Error| format!("{}: {e}", path.display());
    match keep {
        Some(len) => {
            let file = OpenOptions::new()
                .read(true)
                .write(true)
                .open(path)
                .map_err(err)?;
            file.set_len(len).map_err(err)?;
            let mut file = file;
            file.seek(SeekFrom::End(0)).map_err(err)?;
            Ok(file)
        }
        None => File::create(path).map_err(err),
    }
}

fn is_csv(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("csv"))
}

impl Outputs {
    fn open(args: &ValidateArgs, saved: Option<&Saved>) -> Result<Self, String> {
        let accepted = args
            .accepted
            .as_deref()
            .map(|p| open_output(p, saved.map(|s| s.accepted_bytes)).map(BufWriter::new))
            .transpose()?;
        let rejected = args
            .rejected
            .as_deref()
            .map(|p| open_output(p, saved.map(|s| s.rejected_bytes)).map(BufWriter::new))
            .transpose()?;
        let records = match args.records.as_deref() {
            None => None,
            Some(p) => {
                let file = BufWriter::new(open_output(p, saved.map(|s| s.records_bytes))?);
                Some(if is_csv(p) {
                    let mut w = csv::WriterBuilder::new()
                        .has_headers(false)
                        .from_writer(file);
                    if saved.is_none() {
                        w.write_record([
                            "index",
                            "status",
                            "name",
                            "first_line",
                            "byte_offset",
                            "byte_length",
                            "codes",
                            "messages",
                        ])
                        .map_err(|e| e.to_string())?;
                    }
                    RecordSink::Csv(Box::new(w))
                } else {
                    RecordSink::Jsonl(file)
                })
            }
        };
        Ok(Self {
            accepted,
            rejected,
            records,
        })
    }

    fn write(&mut self, record: &ValidatedSdfRecord, all_records: bool) -> Result<(), String> {
        let io = |e: std::io::Error| e.to_string();
        let sink = if record.status.is_accepted() {
            &mut self.accepted
        } else {
            &mut self.rejected
        };
        if let Some(w) = sink {
            w.write_all(&record.raw).map_err(io)?;
        }
        if all_records || !record.issues.is_empty() {
            match &mut self.records {
                Some(RecordSink::Jsonl(w)) => {
                    serde_json::to_writer(&mut *w, &record_json(record))
                        .map_err(|e| e.to_string())?;
                    w.write_all(b"\n").map_err(io)?;
                }
                Some(RecordSink::Csv(w)) => {
                    let codes: Vec<String> = record.issues.iter().map(issue_code).collect();
                    let messages: Vec<&str> =
                        record.issues.iter().map(|i| i.message.as_str()).collect();
                    w.write_record([
                        record.index.to_string(),
                        record.status.as_str().to_string(),
                        record.name.clone(),
                        record.first_line.to_string(),
                        record.byte_offset.to_string(),
                        record.raw.len().to_string(),
                        codes.join(";"),
                        messages.join(" | "),
                    ])
                    .map_err(|e| e.to_string())?;
                }
                None => {}
            }
        }
        Ok(())
    }

    /// Flush everything and return the byte length of each output.
    fn flush(&mut self) -> Result<(u64, u64, u64), String> {
        fn len(w: &mut BufWriter<File>) -> Result<u64, String> {
            w.flush().map_err(|e| e.to_string())?;
            w.get_ref()
                .metadata()
                .map(|m| m.len())
                .map_err(|e| e.to_string())
        }
        let a = self.accepted.as_mut().map(len).transpose()?.unwrap_or(0);
        let r = self.rejected.as_mut().map(len).transpose()?.unwrap_or(0);
        let rec = match &mut self.records {
            Some(RecordSink::Jsonl(w)) => len(w)?,
            Some(RecordSink::Csv(w)) => {
                w.flush().map_err(|e| e.to_string())?;
                w.get_ref()
                    .get_ref()
                    .metadata()
                    .map(|m| m.len())
                    .map_err(|e| e.to_string())?
            }
            None => 0,
        };
        Ok((a, r, rec))
    }

    /// Make the flushed outputs durable, before a checkpoint counts them.
    fn sync(&self) -> Result<(), String> {
        let records = match &self.records {
            Some(RecordSink::Jsonl(w)) => Some(w),
            Some(RecordSink::Csv(w)) => Some(w.get_ref()),
            None => None,
        };
        for w in [self.accepted.as_ref(), self.rejected.as_ref(), records]
            .into_iter()
            .flatten()
        {
            w.get_ref().sync_data().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

fn issue_code(i: &SdfIssue) -> String {
    match i.detail {
        Some(d) => format!("{}:{d}", i.code),
        None => i.code.to_string(),
    }
}

fn issue_json(i: &SdfIssue) -> serde_json::Value {
    serde_json::json!({
        "severity": i.severity.as_str(),
        "code": i.code,
        "detail": i.detail,
        "message": i.message,
        "line": i.line,
        "atoms": i.atoms,
        "bonds": i.bonds,
    })
}

fn record_json(r: &ValidatedSdfRecord) -> serde_json::Value {
    serde_json::json!({
        "index": r.index,
        "status": r.status.as_str(),
        "name": r.name,
        "first_line": r.first_line,
        "byte_offset": r.byte_offset,
        "byte_length": r.raw.len(),
        "issues": r.issues.iter().map(issue_json).collect::<Vec<_>>(),
    })
}

fn summary_json(s: &SdfValidationSummary) -> serde_json::Value {
    serde_json::json!({
        "records": s.records,
        "accepted": s.accepted + s.accepted_with_warnings,
        "accepted_without_warnings": s.accepted,
        "accepted_with_warnings": s.accepted_with_warnings,
        "rejected": s.rejected,
        "rejected_by_code": s.rejected_by_code,
        "warnings_by_code": s.warnings_by_code,
        "bytes": s.bytes,
    })
}

fn summary_from_json(v: &serde_json::Value) -> SdfValidationSummary {
    let n = |k: &str| v[k].as_u64().unwrap_or(0) as usize;
    let map = |k: &str| {
        v[k].as_object()
            .map(|m| {
                m.iter()
                    .map(|(k, v)| (k.clone(), v.as_u64().unwrap_or(0) as usize))
                    .collect()
            })
            .unwrap_or_default()
    };
    SdfValidationSummary {
        records: n("records"),
        accepted: n("accepted_without_warnings"),
        accepted_with_warnings: n("accepted_with_warnings"),
        rejected: n("rejected"),
        rejected_by_code: map("rejected_by_code"),
        warnings_by_code: map("warnings_by_code"),
        bytes: v["bytes"].as_u64().unwrap_or(0),
    }
}

const CHECKPOINT_SCHEMA: &str = "chematic-sdf-validate-checkpoint/2";

/// What a resumed run must share with the run that wrote the checkpoint.
struct RunIdentity {
    input_sha256: String,
    configuration: serde_json::Value,
    destinations: serde_json::Value,
}

impl RunIdentity {
    fn of(args: &ValidateArgs) -> Result<Self, String> {
        // The hash reads the input once more, which a pipe cannot do.
        if !std::fs::metadata(&args.input)
            .map_err(|e| format!("{}: {e}", args.input.display()))?
            .is_file()
        {
            return Err(format!(
                "{}: --checkpoint needs a regular input file",
                args.input.display()
            ));
        }
        Ok(Self {
            input_sha256: input_sha256(&args.input)?,
            configuration: serde_json::json!({
                "gzip": is_gzip(&args.compression, &head(&args.input)?)?,
                "chemistry": !args.no_chemistry,
                "max_record_bytes": args.max_record_bytes,
                "all_records": args.all_records,
            }),
            destinations: serde_json::json!({
                "accepted": output_identity(args.accepted.as_deref())?,
                "rejected": output_identity(args.rejected.as_deref())?,
                "records": output_identity(args.records.as_deref())?,
            }),
        })
    }
}

fn head(path: &Path) -> Result<Vec<u8>, String> {
    let mut head = Vec::new();
    File::open(path)
        .and_then(|f| f.take(2).read_to_end(&mut head))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(head)
}

/// Flush and sync the outputs, then record how far they reach.
fn save_checkpoint(
    path: &Path,
    args: &ValidateArgs,
    identity: &RunIdentity,
    checkpoint: SdfCheckpoint,
    summary: &SdfValidationSummary,
    outputs: &mut Outputs,
) -> Result<(), String> {
    let sizes = outputs.flush()?;
    outputs.sync()?;
    let doc = serde_json::json!({
        "schema": CHECKPOINT_SCHEMA,
        "input": args.input.display().to_string(),
        "input_sha256": identity.input_sha256,
        "configuration": identity.configuration,
        "destinations": identity.destinations,
        "next_index": checkpoint.next_index,
        "byte_offset": checkpoint.byte_offset,
        "line": checkpoint.line,
        "summary": summary_json(summary),
        "outputs": {"accepted": sizes.0, "rejected": sizes.1, "records": sizes.2},
    });
    write_checkpoint(path, &doc)
}

/// Read the checkpoint and check, before any output is touched, that it
/// belongs to this run.
fn read_checkpoint(path: &Path, identity: &RunIdentity) -> Result<Saved, String> {
    let fail = |what: &str| format!("{}: {what}", path.display());
    let text = std::fs::read_to_string(path).map_err(|e| fail(&e.to_string()))?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| fail(&e.to_string()))?;
    if v["schema"] == "chematic-sdf-validate-checkpoint/1" {
        return Err(fail(
            "checkpoint from an earlier version cannot be checked; start a new run",
        ));
    }
    if v["schema"] != CHECKPOINT_SCHEMA {
        return Err(fail("not a validate checkpoint"));
    }
    if v["input_sha256"].as_str() != Some(identity.input_sha256.as_str()) {
        return Err(fail("the input changed since the checkpoint"));
    }
    if v["configuration"] != identity.configuration {
        return Err(fail("the options differ from those of the checkpoint"));
    }
    if v["destinations"] != identity.destinations {
        return Err(fail("the output paths differ from those of the checkpoint"));
    }
    let number = |value: &serde_json::Value| {
        value
            .as_u64()
            .ok_or_else(|| fail("checkpoint is incomplete"))
    };
    let next_index = number(&v["next_index"])?;
    if number(&v["summary"]["records"])? != next_index {
        return Err(fail("checkpoint totals do not match progress"));
    }
    Ok(Saved {
        checkpoint: SdfCheckpoint {
            next_index: next_index as usize,
            byte_offset: number(&v["byte_offset"])?,
            line: number(&v["line"])? as usize,
        },
        summary: summary_from_json(&v["summary"]),
        accepted_bytes: number(&v["outputs"]["accepted"])?,
        rejected_bytes: number(&v["outputs"]["rejected"])?,
        records_bytes: number(&v["outputs"]["records"])?,
    })
}

/// Cutting an output shorter than its checkpoint size would pad it with zeros.
fn check_output_lengths(args: &ValidateArgs, saved: &Saved) -> Result<(), String> {
    for (path, size) in [
        (&args.accepted, saved.accepted_bytes),
        (&args.rejected, saved.rejected_bytes),
        (&args.records, saved.records_bytes),
    ] {
        let Some(path) = path else { continue };
        let actual = std::fs::metadata(path)
            .map_err(|e| format!("{}: {e}", path.display()))?
            .len();
        if actual < size {
            return Err(format!(
                "{}: shorter than its checkpoint size ({actual} < {size}); start a new run",
                path.display()
            ));
        }
    }
    Ok(())
}

/// Whether `--compression` and the first bytes of the input select gzip.
fn is_gzip(compression: &str, head: &[u8]) -> Result<bool, String> {
    match compression {
        "gzip" => Ok(true),
        "plain" => Ok(false),
        "auto" => Ok(head.starts_with(&[0x1f, 0x8b])),
        other => Err(format!(
            "--compression must be auto, plain or gzip, not {other}"
        )),
    }
}

/// Open the input positioned at decoded `offset`.
fn open_input(path: &Path, compression: &str, offset: u64) -> Result<Box<dyn BufRead>, String> {
    let err = |e: std::io::Error| format!("{}: {e}", path.display());
    let mut file = File::open(path).map_err(err)?;
    let mut magic = [0u8; 2];
    let got = file.read(&mut magic).map_err(err)?;
    file.seek(SeekFrom::Start(0)).map_err(err)?;
    if is_gzip(compression, &magic[..got])? {
        let input =
            chematic_mol::SdfInput::new(file, chematic_mol::SdfCompression::Gzip).map_err(err)?;
        let mut reader: Box<dyn BufRead> = Box::new(input);
        skip_decoded_bytes(&mut reader, offset).map_err(err)?;
        Ok(reader)
    } else {
        file.seek(SeekFrom::Start(offset)).map_err(err)?;
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

fn thousands(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn text_summary(s: &SdfValidationSummary, elapsed: f64) -> String {
    let mut out = String::new();
    let row = |out: &mut String, label: &str, n: usize| {
        out.push_str(&format!("{label:<26}{:>12}\n", thousands(n)));
    };
    row(&mut out, "Records", s.records);
    row(&mut out, "Accepted", s.accepted + s.accepted_with_warnings);
    row(&mut out, "  with warnings", s.accepted_with_warnings);
    row(&mut out, "Rejected", s.rejected);
    if !s.rejected_by_code.is_empty() {
        out.push_str("\nRejected by cause\n");
        let mut codes: Vec<_> = s.rejected_by_code.iter().collect();
        codes.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
        for (code, n) in codes {
            row(&mut out, &format!("  {code}"), *n);
        }
    }
    if !s.warnings_by_code.is_empty() {
        out.push_str("\nWarnings\n");
        for (code, n) in &s.warnings_by_code {
            row(&mut out, &format!("  {code}"), *n);
        }
    }
    out.push_str(&format!(
        "\n{:.1} s, {:.0} records/s\n",
        elapsed,
        s.records as f64 / elapsed.max(1e-9)
    ));
    out
}

/// Argument problems that should exit with status 2 before any I/O.
fn usage_error(args: &ValidateArgs) -> Option<String> {
    if args.resume && args.checkpoint.is_none() {
        return Some("--resume needs --checkpoint".to_string());
    }
    if !matches!(args.compression.as_str(), "auto" | "plain" | "gzip") {
        return Some(format!(
            "--compression must be auto, plain or gzip, not {}",
            args.compression
        ));
    }
    if args.max_record_bytes == 0 {
        return Some("--max-record-bytes must be positive".to_string());
    }
    None
}

/// Run `chematic validate` and exit with the documented status:
/// 0 every record accepted, 1 some record rejected, 2 argument error,
/// 3 I/O error.
pub(crate) fn run_command(args: &ValidateArgs) -> Result<(), String> {
    if let Some(message) = usage_error(args) {
        return Err(message);
    }
    match run(args) {
        Ok((text, summary)) => {
            println!("{text}");
            if summary.rejected > 0 {
                std::process::exit(1);
            }
            Ok(())
        }
        Err(error) => {
            eprintln!("chematic: {error}");
            std::process::exit(3);
        }
    }
}

/// Validate the input; returns the text (or JSON) to print and the summary.
pub(crate) fn run(args: &ValidateArgs) -> Result<(String, SdfValidationSummary), String> {
    let identity = match &args.checkpoint {
        Some(_) => Some(RunIdentity::of(args)?),
        None => None,
    };
    let checkpoint_file = args.checkpoint.as_deref().zip(identity.as_ref());
    let saved = if args.resume {
        let (path, identity) = checkpoint_file.ok_or("--resume needs --checkpoint")?;
        let saved = read_checkpoint(path, identity)?;
        check_output_lengths(args, &saved)?;
        Some(saved)
    } else {
        None
    };
    let start_point = saved.as_ref().map(|s| s.checkpoint).unwrap_or_default();
    let reader = open_input(&args.input, &args.compression, start_point.byte_offset)?;
    let options = SdfValidateOptions {
        chemistry: !args.no_chemistry,
        max_record_bytes: args.max_record_bytes,
        keep_records: false,
    };
    let mut outputs = Outputs::open(args, saved.as_ref())?;
    let mut summary = saved
        .as_ref()
        .map(|s| s.summary.clone())
        .unwrap_or_default();
    let mut validator = SdfValidator::resume(reader, options, start_point);
    let started = Instant::now();
    let mut since_checkpoint = 0usize;
    let mut examples = Vec::new();
    while let Some(record) = validator.next() {
        outputs.write(&record, args.all_records)?;
        summary.add(&record);
        if record.status == SdfRecordStatus::Rejected && examples.len() < 20 {
            examples.push(record_json(&record));
        }
        since_checkpoint += 1;
        if since_checkpoint >= args.checkpoint_every.max(1) {
            since_checkpoint = 0;
            if let Some((path, identity)) = checkpoint_file {
                let at = validator.checkpoint();
                save_checkpoint(path, args, identity, at, &summary, &mut outputs)?;
            }
            if args.progress {
                let secs = started.elapsed().as_secs_f64();
                eprintln!(
                    "records {}  rejected {}  {:.0} records/s",
                    thousands(summary.records),
                    thousands(summary.rejected),
                    (summary.records - saved.as_ref().map_or(0, |s| s.summary.records)) as f64
                        / secs.max(1e-9)
                );
            }
        }
    }
    if let Some(error) = validator.io_error() {
        return Err(format!(
            "{}: read error after record {}: {error}",
            args.input.display(),
            summary.records
        ));
    }
    outputs.flush()?;
    if let Some((path, identity)) = checkpoint_file {
        let at = validator.checkpoint();
        save_checkpoint(path, args, identity, at, &summary, &mut outputs)?;
    }
    let elapsed = started.elapsed().as_secs_f64();
    let report = serde_json::json!({
        "schema": "chematic-sdf-validate-report/1",
        "input": args.input.display().to_string(),
        "chemistry_checks": !args.no_chemistry,
        "resumed_from_record": saved.as_ref().map(|s| s.checkpoint.next_index),
        "summary": summary_json(&summary),
        "elapsed_seconds": elapsed,
        "outputs": {
            "accepted": args.accepted.as_ref().map(|p| p.display().to_string()),
            "rejected": args.rejected.as_ref().map(|p| p.display().to_string()),
            "records": args.records.as_ref().map(|p| p.display().to_string()),
        },
        "rejected_examples": examples,
    });
    if let Some(path) = &args.report {
        std::fs::write(
            path,
            serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?,
        )
        .map_err(|e| format!("{}: {e}", path.display()))?;
    }
    let text = if args.json {
        report.to_string()
    } else {
        text_summary(&summary, elapsed)
    };
    Ok((text, summary))
}

#[cfg(test)]
mod tests;
