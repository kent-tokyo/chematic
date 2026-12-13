//! `chematic diff` and `chematic convert --checked` for non-MOL2 output:
//! record-by-record conversion that writes each record, reads it back,
//! compares it with the source and keeps or rejects it.
//!
//! Exit status: 0 every record accepted (or identical), 1 some record
//! rejected (or different), 2 argument error, 3 I/O error.

use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use chematic_mol::{
    HubCheckPolicy, HubCheckedRecord, HubOptions, HubStructure, hub_check_structure, hub_format,
};

/// Batch options of `chematic convert --checked`.
#[derive(clap::Args, Debug, Default)]
pub(crate) struct CheckedBatchArgs {
    /// strict (reject changed, lost, unverified), allow_loss (reject changed,
    /// unverified) or report_only. Default strict.
    #[arg(long)]
    pub policy: Option<String>,
    /// stop (default: end at the first rejected record) or continue.
    #[arg(long)]
    pub on_error: Option<String>,
    /// Write one JSON line per record (status, differences, fields) here.
    #[arg(long)]
    pub report: Option<PathBuf>,
    /// Write rejected records here, as their source text (SDF / SMILES
    /// input) or rewritten in the input format.
    #[arg(long)]
    pub rejected: Option<PathBuf>,
    /// Save progress here after every chunk (SDF / SMILES input, --output file).
    #[arg(long)]
    pub checkpoint: Option<PathBuf>,
    /// Continue from --checkpoint.
    #[arg(long)]
    pub resume: bool,
    /// Worker threads (default: all cores); output order is always input order.
    #[arg(long)]
    pub jobs: Option<usize>,
}

impl CheckedBatchArgs {
    pub(crate) fn any_set(&self) -> bool {
        self.policy.is_some()
            || self.on_error.is_some()
            || self.report.is_some()
            || self.rejected.is_some()
            || self.checkpoint.is_some()
            || self.resume
            || self.jobs.is_some()
    }
}

/// Arguments of `chematic diff`.
#[derive(clap::Args, Debug)]
pub(crate) struct DiffArgs {
    /// First file (the source).
    pub first: PathBuf,
    /// Second file (the target).
    pub second: PathBuf,
    /// Format of the first file (`auto` detects it).
    #[arg(long, default_value = "auto")]
    pub first_format: String,
    /// Format of the second file (`auto` detects it).
    #[arg(long, default_value = "auto")]
    pub second_format: String,
    /// Print one JSON document instead of text.
    #[arg(long)]
    pub json: bool,
    /// List every record, not only those that differ.
    #[arg(long)]
    pub all: bool,
    /// Maximum size of each file in bytes.
    #[arg(long, default_value_t = 256 * 1024 * 1024)]
    pub max_input_bytes: usize,
}

const CHUNK: usize = 256;

fn io_fail(message: String) -> ! {
    eprintln!("chematic: {message}");
    std::process::exit(3)
}

/// The value, or exit 3 naming `what`.
fn io_ok<T>(result: std::io::Result<T>, what: &dyn std::fmt::Display) -> T {
    result.unwrap_or_else(|e| io_fail(format!("{what}: {e}")))
}

pub(crate) fn is_mol2(format: &str, output: Option<&PathBuf>) -> bool {
    resolve_output(format, output).is_ok_and(|f| f == "mol2")
}

fn resolve_output(format: &str, output: Option<&PathBuf>) -> Result<&'static str, String> {
    if format.eq_ignore_ascii_case("auto") {
        let name = output
            .map(|p| p.to_string_lossy().into_owned())
            .ok_or("--output-format auto needs an --output file name")?;
        return chematic_mol::hub_detect_format(Some(&name), "")
            .ok_or_else(|| "could not tell the output format from the file name".to_string());
    }
    hub_format(format)
        .map(|f| f.id)
        .ok_or_else(|| format!("unknown format {format}"))
}

fn resolve_input(format: &str, path: Option<&Path>, head: &[u8]) -> Result<&'static str, String> {
    if !format.eq_ignore_ascii_case("auto") {
        return hub_format(format)
            .map(|f| f.id)
            .ok_or_else(|| format!("unknown format {format}"));
    }
    if head.starts_with(b"VjCD0100") {
        return Ok("cdx");
    }
    let name = path.map(|p| {
        let s = p.to_string_lossy();
        s.strip_suffix(".gz").unwrap_or(&s).to_string()
    });
    let text = String::from_utf8_lossy(&head[..head.len().min(1 << 20)]);
    chematic_mol::hub_detect_format(name.as_deref(), &text)
        .ok_or_else(|| "could not detect the input format; pass --input-format".to_string())
}

fn read_file(path: &Path, limit: usize) -> Vec<u8> {
    let file = File::open(path).unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    let mut input = chematic_mol::SdfInput::new(file, chematic_mol::SdfCompression::Auto)
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    let mut bytes = Vec::new();
    (&mut input)
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    if bytes.len() > limit {
        io_fail(format!("{}: larger than {limit} bytes", path.display()));
    }
    bytes
}

fn diff_record_json(
    index: usize,
    a: &HubStructure,
    diff: &chematic_mol::chem_diff::MolDiff,
) -> serde_json::Value {
    serde_json::json!({
        "index": index,
        "title": a.title.trim(),
        "same": diff.same,
        "worst": diff.worst().as_str(),
        "source_smiles": diff.source_smiles,
        "target_smiles": diff.target_smiles,
        "differences": diff.differences().collect::<Vec<_>>(),
    })
}

/// `chematic diff`.
pub(crate) fn diff(args: &DiffArgs) -> Result<(), String> {
    let options = HubOptions {
        max_input_bytes: args.max_input_bytes,
        ..HubOptions::default()
    };
    let mut sides = Vec::new();
    for (path, format) in [
        (&args.first, &args.first_format),
        (&args.second, &args.second_format),
    ] {
        let bytes = read_file(path, args.max_input_bytes);
        let id = resolve_input(format, Some(path), &bytes)?;
        let structures = chematic_mol::hub_read_bytes(id, &bytes, &options)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        sides.push(structures);
    }
    let (a, b) = (&sides[0], &sides[1]);
    let mut rows = Vec::new();
    let mut different = 0usize;
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        let graphs = (x.molecule.as_ref(), y.molecule.as_ref());
        let row = match graphs {
            (Some(m), Some(n)) => {
                let d = chematic_mol::chem_diff::diff_molecules(m, n);
                different += usize::from(!d.same);
                (!d.same || args.all).then(|| diff_record_json(i, x, &d))
            }
            _ => {
                different += 1;
                Some(
                    serde_json::json!({"index": i, "title": x.title.trim(), "same": false,
                    "error": "a record has no molecular graph"}),
                )
            }
        };
        rows.extend(row);
    }
    let count_differs = a.len() != b.len();
    let doc = serde_json::json!({
        "schema": "chematic-diff/1",
        "records": [a.len(), b.len()],
        "compared": a.len().min(b.len()),
        "different": different,
        "record_count_differs": count_differs,
        "rows": rows,
    });
    if args.json {
        println!("{doc}");
    } else {
        print!("{}", diff_text(&doc));
    }
    if different > 0 || count_differs {
        std::process::exit(1);
    }
    Ok(())
}

fn diff_text(doc: &serde_json::Value) -> String {
    let mut out = String::new();
    for row in doc["rows"].as_array().into_iter().flatten() {
        let title = row["title"].as_str().unwrap_or("");
        out.push_str(&format!("record {} {title}\n", row["index"]));
        if let Some(e) = row["error"].as_str() {
            out.push_str(&format!("  error: {e}\n"));
        }
        for d in row["differences"].as_array().into_iter().flatten() {
            out.push_str(&format!(
                "  {:<20} {:<10} {}\n",
                d["aspect"].as_str().unwrap_or(""),
                d["status"].as_str().unwrap_or(""),
                d["detail"].as_str().unwrap_or("")
            ));
        }
    }
    out.push_str(&format!(
        "{} records compared, {} different{}\n",
        doc["compared"],
        doc["different"],
        if doc["record_count_differs"] == true {
            format!(
                " (record counts {} and {})",
                doc["records"][0], doc["records"][1]
            )
        } else {
            String::new()
        }
    ));
    out
}

/// One input record: index, first line, raw source bytes (when streamed).
struct RawRecord {
    index: usize,
    line: usize,
    raw: Vec<u8>,
}

/// Streams SDF records or SMILES lines from a reader.
struct Stream<R: BufRead> {
    reader: R,
    sdf: bool,
    next_index: usize,
    line: usize,
    offset: u64,
}

impl<R: BufRead> Stream<R> {
    fn next_record(&mut self) -> std::io::Result<Option<RawRecord>> {
        let mut raw = Vec::new();
        let mut first_line = None;
        loop {
            let before = raw.len();
            let n = self.reader.read_until(b'\n', &mut raw)?;
            if n == 0 {
                break;
            }
            self.line += 1;
            self.offset += n as u64;
            let trimmed = raw[before..].trim_ascii();
            if !self.sdf && (trimmed.is_empty() || trimmed.starts_with(b"#")) {
                // Blank and comment lines between SMILES records are skipped.
                raw.truncate(before);
                continue;
            }
            first_line.get_or_insert(self.line);
            if !self.sdf || trimmed == b"$$$$" {
                break;
            }
        }
        if raw.iter().all(u8::is_ascii_whitespace) {
            return Ok(None);
        }
        let index = self.next_index;
        self.next_index += 1;
        Ok(Some(RawRecord {
            index,
            line: first_line.unwrap_or(self.line),
            raw,
        }))
    }
}

/// Convert one raw record: read it, then check each structure.
fn check_raw(
    record: &RawRecord,
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
    policy: HubCheckPolicy,
) -> HubCheckedRecord {
    match chematic_mol::hub_read_bytes(input_format, &record.raw, options) {
        Ok(s) if s.len() == 1 => {
            hub_check_structure(record.index, &s[0], output_format, options, policy)
        }
        Ok(s) => failed(record.index, format!("record holds {} structures", s.len())),
        Err(e) => failed(record.index, format!("read: {e}")),
    }
}

fn failed(index: usize, error: String) -> HubCheckedRecord {
    HubCheckedRecord {
        index,
        title: String::new(),
        accepted: false,
        output: None,
        diff: None,
        fields: Vec::new(),
        error: Some(error),
    }
}

fn record_json(r: &HubCheckedRecord, line: Option<usize>) -> serde_json::Value {
    let differences: Vec<_> = r.diff.iter().flat_map(|d| d.differences()).collect();
    serde_json::json!({
        "index": r.index,
        "line": line,
        "title": r.title.trim(),
        "status": if r.accepted { "accepted" } else { "rejected" },
        "worst": r.worst().as_str(),
        "differences": differences,
        "fields": r.fields,
        "error": r.error,
    })
}

#[derive(Default)]
struct Totals {
    records: usize,
    accepted: usize,
    rejected: usize,
    by_cause: std::collections::BTreeMap<String, usize>,
}

impl Totals {
    fn add(&mut self, r: &HubCheckedRecord) {
        self.records += 1;
        if r.accepted {
            self.accepted += 1;
            return;
        }
        self.rejected += 1;
        let cause = match (&r.diff, &r.error) {
            (_, Some(e)) => format!("error: {}", e.split(':').next().unwrap_or(e)),
            (Some(d), None) => d
                .differences()
                .map(|a| format!("{}:{}", a.aspect, a.status.as_str()))
                .collect::<Vec<_>>()
                .join("+"),
            (None, None) => "unverified".into(),
        };
        *self.by_cause.entry(cause).or_default() += 1;
    }

    fn json(&self) -> serde_json::Value {
        serde_json::json!({"records": self.records, "accepted": self.accepted,
            "rejected": self.rejected, "rejected_by_cause": self.by_cause})
    }

    fn from_json(v: &serde_json::Value) -> Self {
        let n = |k: &str| v[k].as_u64().unwrap_or(0) as usize;
        Self {
            records: n("records"),
            accepted: n("accepted"),
            rejected: n("rejected"),
            by_cause: v["rejected_by_cause"]
                .as_object()
                .map(|m| {
                    m.iter()
                        .map(|(k, c)| (k.clone(), c.as_u64().unwrap_or(0) as usize))
                        .collect()
                })
                .unwrap_or_default(),
        }
    }
}

/// Output files, truncated to checkpoint sizes on resume.
struct Sinks {
    output: Box<dyn Write>,
    output_file: Option<PathBuf>,
    report: Option<BufWriter<File>>,
    rejected: Option<BufWriter<File>>,
}

fn open_sink(path: &Path, keep: Option<u64>) -> BufWriter<File> {
    let name = path.display();
    let file = match keep {
        Some(size) => {
            let mut f = io_ok(OpenOptions::new().read(true).write(true).open(path), &name);
            io_ok(f.set_len(size), &name);
            io_ok(f.seek(SeekFrom::End(0)), &name);
            f
        }
        None => io_ok(File::create(path), &name),
    };
    BufWriter::with_capacity(1 << 20, file)
}

impl Sinks {
    fn open(args: &crate::hub_cli::ConvertCli, saved: Option<&serde_json::Value>) -> Self {
        let size = |k: &str| saved.map(|v| v["outputs"][k].as_u64().unwrap_or(0));
        let output: Box<dyn Write> = match &args.output {
            Some(path) => Box::new(open_sink(path, size("output"))),
            None => Box::new(BufWriter::new(std::io::stdout())),
        };
        Self {
            output,
            output_file: args.output.clone(),
            report: args
                .batch
                .report
                .as_deref()
                .map(|p| open_sink(p, size("report"))),
            rejected: args
                .batch
                .rejected
                .as_deref()
                .map(|p| open_sink(p, size("rejected"))),
        }
    }

    fn flush_sizes(&mut self) -> serde_json::Value {
        io_ok(self.output.flush(), &"output");
        let len = |w: &mut Option<BufWriter<File>>| {
            w.as_mut().map_or(0, |w| {
                io_ok(w.flush(), &"output");
                io_ok(w.get_ref().metadata(), &"output").len()
            })
        };
        let output = self
            .output_file
            .as_ref()
            .map_or(0, |p| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0));
        serde_json::json!({"output": output, "report": len(&mut self.report), "rejected": len(&mut self.rejected)})
    }
}

struct Plan {
    input_format: &'static str,
    output_format: &'static str,
    policy: HubCheckPolicy,
    stop_on_error: bool,
    options: HubOptions,
    jobs: usize,
}

/// Reaction formats of the hub, which the record check does not cover.
const REACTION_FORMATS: [&str; 5] = ["rsmi", "rxn", "cmlr", "rinchi", "rdf"];

fn plan(args: &crate::hub_cli::ConvertCli, head: &[u8]) -> Result<Plan, String> {
    let b = &args.batch;
    let policy = match &b.policy {
        None => HubCheckPolicy::Strict,
        Some(p) => {
            HubCheckPolicy::parse(p).ok_or("--policy must be strict, allow_loss or report_only, optionally followed by +title, +properties and/or +coordinates")?
        }
    };
    let stop_on_error = match b.on_error.as_deref() {
        None | Some("stop") => true,
        Some("continue") => false,
        Some(other) => return Err(format!("--on-error must be stop or continue, not {other}")),
    };
    if b.resume && b.checkpoint.is_none() {
        return Err("--resume needs --checkpoint".into());
    }
    if b.checkpoint.is_some() && args.output.is_none() {
        return Err("--checkpoint needs --output".into());
    }
    if b.jobs == Some(0) {
        return Err("--jobs must be at least 1".into());
    }
    let input_format = resolve_input(&args.input_format, args.input.as_deref(), head)?;
    let output_format = resolve_output(&args.output_format, args.output.as_ref())?;
    let spec = hub_format(output_format).ok_or("unknown output format")?;
    // The check compares molecules one record at a time; a reaction would
    // be split into its molecules and written as an inconsistent file.
    for format in [input_format, output_format] {
        if REACTION_FORMATS.contains(&format) {
            return Err(format!(
                "--checked compares molecules; {format} is a reaction format (convert it without --checked)"
            ));
        }
    }
    if !spec.write || !spec.read {
        return Err(format!(
            "--checked needs an output format chematic can write and read back; {output_format} cannot"
        ));
    }
    let options = HubOptions {
        frames: if args.all_frames {
            chematic_mol::HubFrames::All
        } else {
            chematic_mol::HubFrames::Last
        },
        perceive_bonds: !args.no_bond_perception,
        pdb_explicit_connectivity: args.pdb_explicit_connectivity,
        max_input_bytes: args.max_input_bytes,
        ..HubOptions::default()
    };
    let jobs = b
        .jobs
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()));
    Ok(Plan {
        input_format,
        output_format,
        policy,
        stop_on_error,
        options,
        jobs,
    })
}

fn process_chunk(
    plan: &Plan,
    pool: &rayon::ThreadPool,
    chunk: &[RawRecord],
) -> Vec<HubCheckedRecord> {
    use rayon::prelude::*;
    pool.install(|| {
        chunk
            .par_iter()
            .map(|r| {
                check_raw(
                    r,
                    plan.input_format,
                    plan.output_format,
                    &plan.options,
                    plan.policy,
                )
            })
            .collect()
    })
}

/// Write one record's results; returns false when the run must stop.
fn emit(
    sinks: &mut Sinks,
    plan: &Plan,
    r: &HubCheckedRecord,
    raw: Option<&RawRecord>,
    totals: &mut Totals,
) -> bool {
    totals.add(r);
    if let Some(report) = sinks.report.as_mut() {
        io_ok(
            writeln!(report, "{}", record_json(r, raw.map(|x| x.line))),
            &"report",
        );
    }
    if r.accepted {
        if let Some(bytes) = &r.output {
            io_ok(sinks.output.write_all(bytes), &"output");
        }
        return true;
    }
    if let (Some(rej), Some(raw)) = (sinks.rejected.as_mut(), raw) {
        io_ok(rej.write_all(&raw.raw), &"rejected");
    }
    !plan.stop_on_error
}

// Resolve parent directories for destinations which do not yet exist.
fn output_identity(path: Option<&Path>) -> Result<Option<Vec<u8>>, String> {
    let Some(path) = path else { return Ok(None) };
    let resolved = if path.exists() {
        std::fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?
    } else {
        if std::fs::symlink_metadata(path).is_ok() {
            return Err(format!("{}: cannot resolve destination", path.display()));
        }
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let filename = path
            .file_name()
            .ok_or_else(|| format!("{}: invalid destination", path.display()))?;
        std::fs::canonicalize(parent)
            .map_err(|e| format!("{}: {e}", parent.display()))?
            .join(filename)
    };
    path_identity_bytes(&resolved).map(Some)
}

fn path_identity_bytes(path: &Path) -> Result<Vec<u8>, String> {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        Ok(path.as_os_str().as_bytes().to_vec())
    }
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStrExt;
        Ok(path
            .as_os_str()
            .encode_wide()
            .flat_map(u16::to_le_bytes)
            .collect())
    }
    #[cfg(not(any(unix, windows)))]
    {
        path.to_str()
            .map(|s| s.as_bytes().to_vec())
            .ok_or_else(|| format!("{}: destination path cannot be encoded", path.display()))
    }
}

// Hash the original file bytes, including compression, in bounded memory.
fn input_sha256(path: &Path) -> Result<String, String> {
    use sha2::{Digest, Sha256};
    let mut file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut hash = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hash.update(&buf[..n]);
    }
    let digest = hash.finalize();
    Ok(digest.iter().map(|byte| format!("{byte:02x}")).collect())
}

fn write_checkpoint(
    path: &Path,
    next_index: usize,
    offset: u64,
    line: usize,
    totals: &Totals,
    outputs: serde_json::Value,
    policy: HubCheckPolicy,
    input_digest: &str,
    configuration: &serde_json::Value,
    destinations: &serde_json::Value,
) {
    let doc = serde_json::json!({
        "schema": "chematic-convert-checked-checkpoint/1",
        "next_index": next_index, "byte_offset": offset, "line": line,
        "totals": totals.json(), "outputs": outputs, "policy": policy, "input_sha256": input_digest, "configuration": configuration, "destinations": destinations,
    });
    let tmp = path.with_extension("tmp");
    std::fs::write(&tmp, doc.to_string())
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", tmp.display())));
    std::fs::rename(&tmp, path).unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
}

fn finish(
    totals: &Totals,
    sinks: &mut Sinks,
    args: &crate::hub_cli::ConvertCli,
    stopped: bool,
) -> Result<(), String> {
    sinks.flush_sizes();
    let summary = serde_json::json!({"schema": "chematic-convert-checked/1", "stopped_early": stopped, "totals": totals.json()});
    if args.output.is_some() {
        println!("{summary}");
    } else {
        eprintln!("{summary}");
    }
    if totals.rejected > 0 {
        std::process::exit(1);
    }
    Ok(())
}

// Fail closed on incomplete or inconsistent checkpoint progress instead of
// interpreting missing values as zero and appending duplicate records.
fn validate_checkpoint_progress(v: &serde_json::Value) -> Result<(), String> {
    let number = |v: &serde_json::Value, key: &str| -> Result<usize, String> {
        v.get(key)
            .and_then(serde_json::Value::as_u64)
            .and_then(|n| usize::try_from(n).ok())
            .ok_or_else(|| format!("checkpoint has invalid {key}"))
    };
    let next = number(v, "next_index")?;
    v.get("byte_offset")
        .and_then(serde_json::Value::as_u64)
        .ok_or("checkpoint has invalid byte_offset")?;
    number(v, "line")?;
    let totals = &v["totals"];
    let records = number(totals, "records")?;
    let accepted = number(totals, "accepted")?;
    let rejected = number(totals, "rejected")?;
    if next != records || accepted.checked_add(rejected) != Some(records) {
        return Err("checkpoint totals do not match progress".into());
    }
    let causes = totals["rejected_by_cause"]
        .as_object()
        .ok_or("checkpoint has invalid rejected_by_cause")?;
    let mut cause_total = 0usize;
    for count in causes.values() {
        let count = count
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .ok_or("checkpoint has invalid cause count")?;
        cause_total = cause_total
            .checked_add(count)
            .ok_or("checkpoint cause counts overflow")?;
    }
    if cause_total != rejected {
        return Err("checkpoint cause counts do not match rejected total".into());
    }
    for key in ["output", "report", "rejected"] {
        v["outputs"]
            .get(key)
            .and_then(serde_json::Value::as_u64)
            .ok_or_else(|| format!("checkpoint has invalid {key} size"))?;
    }
    Ok(())
}

/// Check all saved lengths before opening any output for truncation.
fn validate_resume_outputs(
    args: &crate::hub_cli::ConvertCli,
    saved: &serde_json::Value,
) -> Result<(), String> {
    for (name, path) in [
        ("output", args.output.as_deref()),
        ("report", args.batch.report.as_deref()),
        ("rejected", args.batch.rejected.as_deref()),
    ] {
        let Some(path) = path else { continue };
        let size = saved["outputs"][name]
            .as_u64()
            .ok_or_else(|| format!("checkpoint is missing the {name} output size"))?;
        let actual = std::fs::metadata(path)
            .map_err(|e| format!("{}: {e}", path.display()))?
            .len();
        if actual < size {
            return Err(format!(
                "{}: {name} is shorter than its checkpoint size ({actual} < {size})",
                path.display()
            ));
        }
    }
    Ok(())
}

fn read_checkpoint(
    ck: &Path,
    policy: HubCheckPolicy,
    input_digest: Option<&str>,
    configuration: &serde_json::Value,
    destinations: &serde_json::Value,
) -> Result<serde_json::Value, String> {
    let text =
        std::fs::read_to_string(ck).unwrap_or_else(|e| io_fail(format!("{}: {e}", ck.display())));
    let v: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| format!("{}: {e}", ck.display()))?;
    if v["schema"] != "chematic-convert-checked-checkpoint/1" {
        return Err(format!("{}: not a convert checkpoint", ck.display()));
    }
    let saved_policy = v.get("policy").and_then(|p| p.as_str()).ok_or_else(|| {
        format!(
            "{}: checkpoint has no policy; start a new conversion",
            ck.display()
        )
    })?;
    let saved_policy = HubCheckPolicy::parse(saved_policy)
        .ok_or_else(|| format!("{}: unsupported checkpoint policy", ck.display()))?;
    if saved_policy != policy {
        return Err(format!(
            "{}: checkpoint policy differs from --policy",
            ck.display()
        ));
    }
    if v.get("input_sha256").and_then(|s| s.as_str()) != input_digest {
        return Err(format!(
            "{}: checkpoint input digest is missing or differs",
            ck.display()
        ));
    }
    if v.get("configuration") != Some(configuration) {
        return Err(format!(
            "{}: checkpoint conversion configuration is missing or differs",
            ck.display()
        ));
    }
    if v.get("destinations") != Some(destinations) {
        return Err(format!(
            "{}: checkpoint destination paths are missing or differ",
            ck.display()
        ));
    }
    validate_checkpoint_progress(&v)?;
    Ok(v)
}

/// Streamed SDF / SMILES input.
fn run_stream(args: &crate::hub_cli::ConvertCli, plan: &Plan, path: &Path) -> Result<(), String> {
    let destinations = if args.batch.checkpoint.is_some() {
        serde_json::json!({
            "output": output_identity(args.output.as_deref())?,
            "report": output_identity(args.batch.report.as_deref())?,
            "rejected": output_identity(args.batch.rejected.as_deref())?,
        })
    } else {
        serde_json::Value::Null
    };
    let configuration = serde_json::json!({
        "input_format": plan.input_format,
        "output_format": plan.output_format,
        "all_frames": args.all_frames,
        "perceive_bonds": !args.no_bond_perception,
        "pdb_explicit_connectivity": args.pdb_explicit_connectivity,
        "on_error_stop": plan.stop_on_error,
    });
    // Only checkpointed runs pay the cost of hashing the complete input.
    let input_digest = if args.batch.checkpoint.is_some() {
        Some(input_sha256(path)?)
    } else {
        None
    };
    let saved = match (&args.batch.checkpoint, args.batch.resume) {
        (Some(ck), true) => Some(read_checkpoint(
            ck,
            plan.policy,
            input_digest.as_deref(),
            &configuration,
            &destinations,
        )?),
        _ => None,
    };
    let file = File::open(path).unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    let mut reader = chematic_mol::SdfInput::new(file, chematic_mol::SdfCompression::Auto)
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    let skip = saved
        .as_ref()
        .map_or(0, |v| v["byte_offset"].as_u64().unwrap_or(0));
    let skipped = std::io::copy(&mut (&mut reader).take(skip), &mut std::io::sink())
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    if skipped != skip {
        return Err(format!(
            "{}: input ended before checkpoint offset ({skipped} < {skip})",
            path.display()
        ));
    }
    let mut stream = Stream {
        reader,
        sdf: plan.input_format == "sdf",
        next_index: saved
            .as_ref()
            .map_or(0, |v| v["next_index"].as_u64().unwrap_or(0) as usize),
        line: saved
            .as_ref()
            .map_or(0, |v| v["line"].as_u64().unwrap_or(0) as usize),
        offset: skip,
    };
    let mut totals = saved
        .as_ref()
        .map(|v| Totals::from_json(&v["totals"]))
        .unwrap_or_default();
    if let Some(checkpoint) = &saved {
        validate_resume_outputs(args, checkpoint)?;
    }
    let mut sinks = Sinks::open(args, saved.as_ref());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(plan.jobs)
        .build()
        .map_err(|e| e.to_string())?;
    loop {
        let mut chunk = Vec::with_capacity(CHUNK);
        while chunk.len() < CHUNK {
            match stream.next_record() {
                Ok(Some(r)) => chunk.push(r),
                Ok(None) => break,
                Err(e) => io_fail(format!("{}: {e}", path.display())),
            }
        }
        if chunk.is_empty() {
            return finish(&totals, &mut sinks, args, false);
        }
        let results = process_chunk(plan, &pool, &chunk);
        for (r, raw) in results.iter().zip(&chunk) {
            if !emit(&mut sinks, plan, r, Some(raw), &mut totals) {
                return finish(&totals, &mut sinks, args, true);
            }
        }
        if let Some(ck) = &args.batch.checkpoint {
            let sizes = sinks.flush_sizes();
            write_checkpoint(
                ck,
                stream.next_index,
                stream.offset,
                stream.line,
                &totals,
                sizes,
                plan.policy,
                input_digest.as_deref().expect("checkpoint input digest"),
                &configuration,
                &destinations,
            );
        }
    }
}

/// Whole-file input (every other readable format).
fn run_whole(args: &crate::hub_cli::ConvertCli, plan: &Plan, bytes: &[u8]) -> Result<(), String> {
    if args.batch.checkpoint.is_some() {
        return Err("--checkpoint works with SDF and SMILES input only".into());
    }
    let structures = chematic_mol::hub_read_bytes(plan.input_format, bytes, &plan.options)
        .map_err(|e| e.to_string())?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(plan.jobs)
        .build()
        .map_err(|e| e.to_string())?;
    let results: Vec<HubCheckedRecord> = pool.install(|| {
        use rayon::prelude::*;
        structures
            .par_iter()
            .enumerate()
            .map(|(i, s)| hub_check_structure(i, s, plan.output_format, &plan.options, plan.policy))
            .collect()
    });
    let mut totals = Totals::default();
    let mut sinks = Sinks::open(args, None);
    let rewritable = hub_format(plan.input_format).is_some_and(|f| f.write);
    for (r, s) in results.iter().zip(&structures) {
        let raw = (!r.accepted && rewritable)
            .then(|| {
                chematic_mol::hub_write_bytes(
                    plan.input_format,
                    std::slice::from_ref(s),
                    &plan.options,
                )
                .ok()
            })
            .flatten()
            .map(|raw| RawRecord {
                index: r.index,
                line: 0,
                raw,
            });
        let raw = raw.as_ref();
        let keep_going = emit(&mut sinks, plan, r, raw, &mut totals);
        if !keep_going {
            return finish(&totals, &mut sinks, args, true);
        }
    }
    finish(&totals, &mut sinks, args, false)
}

// Resolve existing paths and the parent of new paths before any sink can
// truncate them. Existing hard links are checked by file identity on Unix.
fn checked_path(path: &Path) -> Result<(PathBuf, Option<std::fs::Metadata>), String> {
    match std::fs::metadata(path) {
        Ok(meta) => Ok((
            std::fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?,
            Some(meta),
        )),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            // A dangling symlink cannot be resolved safely as a new path.
            if std::fs::symlink_metadata(path).is_ok() {
                return Err(format!("{}: cannot resolve destination", path.display()));
            }
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let name = path
                .file_name()
                .ok_or_else(|| format!("{}: invalid file path", path.display()))?;
            Ok((
                std::fs::canonicalize(parent)
                    .map_err(|e| format!("{}: {e}", parent.display()))?
                    .join(name),
                None,
            ))
        }
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

fn validate_checked_paths(args: &crate::hub_cli::ConvertCli) -> Result<(), String> {
    let checkpoint_tmp = args
        .batch
        .checkpoint
        .as_ref()
        .map(|p| p.with_extension("tmp"));
    let paths = [
        ("input", args.input.as_deref()),
        ("output", args.output.as_deref()),
        ("report", args.batch.report.as_deref()),
        ("rejected", args.batch.rejected.as_deref()),
        ("checkpoint", args.batch.checkpoint.as_deref()),
        ("checkpoint temporary file", checkpoint_tmp.as_deref()),
    ];
    let mut seen: Vec<(&str, PathBuf, Option<std::fs::Metadata>)> = Vec::new();
    for (name, path) in paths {
        let Some(path) = path else { continue };
        let (resolved, meta) = checked_path(path)?;
        for (other, other_path, other_meta) in &seen {
            let same_path = resolved == *other_path;
            #[cfg(unix)]
            let same = {
                use std::os::unix::fs::MetadataExt;
                same_path
                    || matches!((&meta, other_meta), (Some(a), Some(b)) if a.dev() == b.dev() && a.ino() == b.ino())
            };
            #[cfg(not(unix))]
            let same = {
                let _ = other_meta;
                same_path
            };
            if same {
                return Err(format!("--{name} and --{other} refer to the same file"));
            }
        }
        seen.push((name, resolved, meta));
    }
    Ok(())
}

/// `chematic convert --checked` with non-MOL2 output.
pub(crate) fn convert_checked(args: &crate::hub_cli::ConvertCli) -> Result<(), String> {
    validate_checked_paths(args)?;
    let path = args.input.as_deref();
    let head = match path {
        Some(p) => {
            let mut buf = vec![0u8; 1 << 16];
            let file = File::open(p).unwrap_or_else(|e| io_fail(format!("{}: {e}", p.display())));
            let mut input = chematic_mol::SdfInput::new(file, chematic_mol::SdfCompression::Auto)
                .unwrap_or_else(|e| io_fail(format!("{}: {e}", p.display())));
            let n = input.read(&mut buf).unwrap_or(0);
            buf.truncate(n);
            buf
        }
        None => Vec::new(),
    };
    let plan = plan(args, &head)?;
    match path {
        Some(p) if matches!(plan.input_format, "sdf" | "smi" | "can") => run_stream(args, &plan, p),
        Some(p) => {
            let bytes = read_file(p, args.max_input_bytes);
            run_whole(args, &plan, &bytes)
        }
        None => {
            if args.batch.checkpoint.is_some() {
                return Err("--checkpoint needs --input".into());
            }
            let mut bytes = Vec::new();
            std::io::stdin()
                .take(args.max_input_bytes as u64 + 1)
                .read_to_end(&mut bytes)
                .unwrap_or_else(|e| io_fail(format!("stdin: {e}")));
            run_whole(args, &plan, &bytes)
        }
    }
}

#[cfg(test)]
mod tests;
