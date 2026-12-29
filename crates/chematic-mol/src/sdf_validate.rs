//! Bulk SDF validation: classify every record, keep its exact source bytes.
//!
//! [`SdfValidator`] streams an SDF source (plain or gzip, see
//! [`crate::SdfInput`]) one record at a time and yields a
//! [`ValidatedSdfRecord`] for each: its position (record number, first
//! line, byte offset and length in the decoded input), its name, the exact
//! source bytes, an outcome (accepted, accepted with warnings, rejected) and
//! machine-readable issues.
//!
//! - A record that fails to parse is *rejected* with the parser's error
//!   (`malformed_record`, line numbers made absolute), and the next record
//!   is read normally.
//! - With [`SdfValidateOptions::chemistry`] (default), a parsed record is
//!   also checked the way RDKit sanitizes it
//!   ([`chematic_smiles::rdkit_detect_chemistry_problems`]): atoms over
//!   their allowed valence (`invalid_valence`) and aromatic systems that
//!   cannot be kekulized (`kekulization_failure`) reject the record, with
//!   the atom indices involved. Features outside that model are
//!   `unsupported_feature`.
//! - Rejected wedge/hash centres, rejected E/Z directions and
//!   declared-versus-observed geometry mismatches are *warnings*: the record
//!   is still accepted.
//!
//! Concatenating the `raw` bytes of every yielded record, in order,
//! reproduces the decoded input exactly: blank text between or after
//! records is attached to the neighbouring record. Memory use is bounded by
//! the largest record, not the file. Validation can resume from a
//! [`SdfCheckpoint`] (record number and byte offset of the next record).

use std::io::BufRead;

use crate::error::MolParseError;
use crate::sdf::{SdfFileReader, SdfRecord};

/// How serious an issue is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SdfIssueSeverity {
    /// The record is still accepted.
    Warning,
    /// The record is rejected.
    Error,
}

impl SdfIssueSeverity {
    /// `"warning"` or `"error"`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Warning => "warning",
            Self::Error => "error",
        }
    }
}

/// One problem found in a record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SdfIssue {
    /// Warning or error.
    pub severity: SdfIssueSeverity,
    /// Category: `malformed_record`, `resource_limit`, `invalid_valence`,
    /// `kekulization_failure`, `unsupported_feature`, `empty_structure`,
    /// `stereo_wedge_rejected`, `ez_bond_rejected`, `geometry_mismatch`,
    /// `missing_terminator`.
    pub code: &'static str,
    /// Finer cause where there is one (for `malformed_record`:
    /// `invalid_header`, `invalid_counts_line`, `invalid_atom_line`,
    /// `invalid_bond_line`, `invalid_property_line`, `unknown_element`,
    /// `unexpected_end`, `v3000`, `invalid_utf8`, `io`).
    pub detail: Option<&'static str>,
    /// Human-readable message.
    pub message: String,
    /// Absolute 1-based line in the input, when known.
    pub line: Option<usize>,
    /// Atom indices (0-based, record order) involved.
    pub atoms: Vec<usize>,
    /// Bond indices (0-based, record order) involved.
    pub bonds: Vec<usize>,
}

/// Outcome for one record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SdfRecordStatus {
    /// Parsed (and chemically valid, when checked) with no issue.
    Accepted,
    /// Accepted, with warnings.
    AcceptedWithWarnings,
    /// At least one error.
    Rejected,
}

impl SdfRecordStatus {
    /// `"accepted"`, `"accepted_with_warnings"` or `"rejected"`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Accepted => "accepted",
            Self::AcceptedWithWarnings => "accepted_with_warnings",
            Self::Rejected => "rejected",
        }
    }

    /// Accepted with or without warnings.
    pub fn is_accepted(self) -> bool {
        !matches!(self, Self::Rejected)
    }
}

/// One validated record.
pub struct ValidatedSdfRecord {
    /// 0-based record number in the input.
    pub index: usize,
    /// 1-based line of the record's first line (after any leading blank
    /// text attached to it).
    pub first_line: usize,
    /// Byte offset of `raw` in the decoded input.
    pub byte_offset: u64,
    /// Exact source bytes, including the `$$$$` line and any blank text
    /// attached to this record.
    pub raw: Vec<u8>,
    /// First header line (the molecule name), trimmed.
    pub name: String,
    /// Accepted, accepted with warnings, or rejected.
    pub status: SdfRecordStatus,
    /// Problems found.
    pub issues: Vec<SdfIssue>,
    /// The parsed record, when parsing succeeded.
    pub record: Option<SdfRecord>,
}

/// Options for [`SdfValidator`].
#[derive(Debug, Clone)]
pub struct SdfValidateOptions {
    /// RDKit-style valence and kekulization checks (default `true`).
    pub chemistry: bool,
    /// Largest record in bytes; a longer record is rejected as
    /// `resource_limit` and skipped (default 16 MiB).
    pub max_record_bytes: usize,
    /// Keep the parsed [`SdfRecord`] in each result (default `false`).
    pub keep_records: bool,
}

impl Default for SdfValidateOptions {
    fn default() -> Self {
        Self {
            chemistry: true,
            max_record_bytes: 16 << 20,
            keep_records: false,
        }
    }
}

/// Where to resume validation: the next record's number, its byte offset
/// in the decoded input and its first line.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SdfCheckpoint {
    /// Number of the next record.
    pub next_index: usize,
    /// Decoded byte offset of the next record.
    pub byte_offset: u64,
    /// 1-based line number of the next record's first line.
    pub line: usize,
}

/// Counts over validated records.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SdfValidationSummary {
    /// Records seen.
    pub records: usize,
    /// Accepted without warnings.
    pub accepted: usize,
    /// Accepted with warnings.
    pub accepted_with_warnings: usize,
    /// Rejected.
    pub rejected: usize,
    /// Rejected records by their first error code.
    pub rejected_by_code: std::collections::BTreeMap<String, usize>,
    /// Warnings by code (every warning counted).
    pub warnings_by_code: std::collections::BTreeMap<String, usize>,
    /// Decoded bytes consumed.
    pub bytes: u64,
}

impl SdfValidationSummary {
    /// Count one record.
    pub fn add(&mut self, record: &ValidatedSdfRecord) {
        self.records += 1;
        self.bytes += record.raw.len() as u64;
        match record.status {
            SdfRecordStatus::Accepted => self.accepted += 1,
            SdfRecordStatus::AcceptedWithWarnings => self.accepted_with_warnings += 1,
            SdfRecordStatus::Rejected => {
                self.rejected += 1;
                if let Some(first) = record
                    .issues
                    .iter()
                    .find(|i| i.severity == SdfIssueSeverity::Error)
                {
                    *self
                        .rejected_by_code
                        .entry(first.code.to_string())
                        .or_default() += 1;
                }
            }
        }
        for issue in record
            .issues
            .iter()
            .filter(|i| i.severity == SdfIssueSeverity::Warning)
        {
            *self
                .warnings_by_code
                .entry(issue.code.to_string())
                .or_default() += 1;
        }
    }
}

/// Streaming validator over a decoded SDF byte source.
pub struct SdfValidator<R: BufRead> {
    reader: R,
    options: SdfValidateOptions,
    next_index: usize,
    offset: u64,
    line: usize,
    /// Leading blank text waiting for the next record.
    prefix: Vec<u8>,
    /// A record waiting to see whether blank text follows it.
    held: Option<ValidatedSdfRecord>,
    done: bool,
    io_error: Option<std::io::Error>,
}

/// One raw block read from the input.
struct Block {
    bytes: Vec<u8>,
    terminated: bool,
    oversized: bool,
    lines: usize,
}

impl<R: BufRead> SdfValidator<R> {
    /// Validate from the start of `reader`.
    pub fn new(reader: R, options: SdfValidateOptions) -> Self {
        Self::resume(reader, options, SdfCheckpoint::default())
    }

    /// Continue from `checkpoint`; `reader` must already be positioned at
    /// `checkpoint.byte_offset` of the decoded input (see
    /// [`skip_decoded_bytes`]).
    pub fn resume(reader: R, options: SdfValidateOptions, checkpoint: SdfCheckpoint) -> Self {
        Self {
            reader,
            options,
            next_index: checkpoint.next_index,
            offset: checkpoint.byte_offset,
            line: checkpoint.line.max(1),
            prefix: Vec::new(),
            held: None,
            done: false,
            io_error: None,
        }
    }

    /// Where the next yielded record starts (valid between `next()` calls;
    /// a record held back to collect trailing blank text is not yet
    /// counted).
    pub fn checkpoint(&self) -> SdfCheckpoint {
        match &self.held {
            Some(held) => SdfCheckpoint {
                next_index: held.index,
                byte_offset: held.byte_offset,
                line: held.first_line,
            },
            None => SdfCheckpoint {
                next_index: self.next_index,
                byte_offset: self.offset - self.prefix.len() as u64,
                line: self.line - count_lines(&self.prefix),
            },
        }
    }

    /// An I/O error that ended the stream, if any.
    pub fn io_error(&self) -> Option<&std::io::Error> {
        self.io_error.as_ref()
    }

    fn read_block(&mut self) -> std::io::Result<Option<Block>> {
        let mut bytes = Vec::new();
        let mut lines = 0;
        let mut oversized = false;
        let mut line = Vec::new();
        loop {
            line.clear();
            let n = self.reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                if bytes.is_empty() {
                    return Ok(None);
                }
                return Ok(Some(Block {
                    bytes,
                    terminated: false,
                    oversized,
                    lines,
                }));
            }
            lines += 1;
            let content = line.strip_suffix(b"\n").unwrap_or(&line);
            let content = content.strip_suffix(b"\r").unwrap_or(content);
            let terminator = content == b"$$$$";
            if bytes.len() + line.len() > self.options.max_record_bytes && !terminator {
                oversized = true;
            }
            bytes.extend_from_slice(&line);
            if terminator {
                return Ok(Some(Block {
                    bytes,
                    terminated: true,
                    oversized,
                    lines,
                }));
            }
        }
    }

    fn validate_block(
        &mut self,
        block: Block,
        raw_start: u64,
        first_line: usize,
    ) -> ValidatedSdfRecord {
        let index = self.next_index;
        self.next_index += 1;
        let mut issues = Vec::new();
        let record_text_start = self.prefix.len();
        let mut raw = std::mem::take(&mut self.prefix);
        raw.extend_from_slice(&block.bytes);
        let body = &raw[record_text_start..];
        let name = body
            .split(|&b| b == b'\n')
            .next()
            .map(|l| String::from_utf8_lossy(l).trim().to_string())
            .unwrap_or_default();
        let record_line = first_line + count_lines(&raw[..record_text_start]);
        if !block.terminated {
            issues.push(SdfIssue {
                severity: SdfIssueSeverity::Warning,
                code: "missing_terminator",
                detail: None,
                message: "last record has no $$$$ line".into(),
                line: Some(record_line + block.lines.saturating_sub(1)),
                atoms: Vec::new(),
                bonds: Vec::new(),
            });
        }
        let mut parsed = None;
        if block.oversized {
            issues.push(SdfIssue {
                severity: SdfIssueSeverity::Error,
                code: "resource_limit",
                detail: Some("record_bytes"),
                message: format!(
                    "record exceeds {} bytes ({} bytes)",
                    self.options.max_record_bytes,
                    body.len()
                ),
                line: Some(record_line),
                atoms: Vec::new(),
                bonds: Vec::new(),
            });
        } else {
            match parse_record(body) {
                Ok(record) => {
                    record_issues(&record, self.options.chemistry, &mut issues);
                    parsed = Some(record);
                }
                Err(error) => issues.push(parse_issue(&error, record_line)),
            }
        }
        let status = if issues.iter().any(|i| i.severity == SdfIssueSeverity::Error) {
            SdfRecordStatus::Rejected
        } else if issues.is_empty() {
            SdfRecordStatus::Accepted
        } else {
            SdfRecordStatus::AcceptedWithWarnings
        };
        ValidatedSdfRecord {
            index,
            first_line: record_line,
            byte_offset: raw_start,
            raw,
            name,
            status,
            issues,
            record: if self.options.keep_records {
                parsed
            } else {
                None
            },
        }
    }
}

fn count_lines(bytes: &[u8]) -> usize {
    bytes.iter().filter(|&&b| b == b'\n').count()
}

fn parse_record(body: &[u8]) -> Result<SdfRecord, MolParseError> {
    let mut reader = SdfFileReader::with_limits(
        std::io::Cursor::new(body),
        crate::sdf::SdfParseLimits {
            max_input_bytes: usize::MAX,
            max_record_bytes: usize::MAX,
            max_line_bytes: usize::MAX,
            max_records: 1,
        },
    );
    match reader.next() {
        Some(result) => result,
        None => Err(MolParseError::UnexpectedEnd),
    }
}

fn parse_issue(error: &MolParseError, record_line: usize) -> SdfIssue {
    let at = |line: usize| Some(record_line + line.saturating_sub(1));
    let (code, detail, line) = match error {
        MolParseError::ResourceLimit { .. } => ("resource_limit", Some("parser_limit"), None),
        MolParseError::InvalidHeader { line, .. } => {
            ("malformed_record", Some("invalid_header"), at(*line))
        }
        MolParseError::InvalidCountLine { line, .. } => {
            ("malformed_record", Some("invalid_counts_line"), at(*line))
        }
        MolParseError::InvalidAtomLine { line, .. } => {
            ("malformed_record", Some("invalid_atom_line"), at(*line))
        }
        MolParseError::InvalidBondLine { line, .. } => {
            ("malformed_record", Some("invalid_bond_line"), at(*line))
        }
        MolParseError::InvalidPropertyLine { line, .. } => {
            ("malformed_record", Some("invalid_property_line"), at(*line))
        }
        MolParseError::UnknownElement { line, .. } => {
            ("malformed_record", Some("unknown_element"), at(*line))
        }
        MolParseError::UnexpectedEnd => ("malformed_record", Some("unexpected_end"), None),
        MolParseError::V3000ParseError { line, .. } => {
            ("malformed_record", Some("v3000"), at(*line))
        }
        MolParseError::Io(message) if message.contains("utf-8") || message.contains("UTF-8") => {
            ("malformed_record", Some("invalid_utf8"), None)
        }
        MolParseError::Io(_) => ("malformed_record", Some("io"), None),
    };
    SdfIssue {
        severity: SdfIssueSeverity::Error,
        code,
        detail,
        message: error.to_string(),
        line,
        atoms: Vec::new(),
        bonds: Vec::new(),
    }
}

fn record_issues(record: &SdfRecord, chemistry: bool, issues: &mut Vec<SdfIssue>) {
    let warn =
        |code: &'static str, message: String, atoms: Vec<usize>, bonds: Vec<usize>| SdfIssue {
            severity: SdfIssueSeverity::Warning,
            code,
            detail: None,
            message,
            line: None,
            atoms,
            bonds,
        };
    if record.mol.atom_count() == 0 {
        issues.push(warn(
            "empty_structure",
            "record has no atoms".into(),
            Vec::new(),
            Vec::new(),
        ));
    }
    for d in &record.stereo_diagnostics {
        issues.push(warn(
            "stereo_wedge_rejected",
            format!(
                "wedge/hash stereo at atom {} ignored: {:?}",
                d.atom.0, d.reason
            ),
            vec![d.atom.0 as usize],
            Vec::new(),
        ));
    }
    for d in &record.ez_diagnostics {
        // Cumulated systems (S(=O)=O, allenes, ...) and bonds the file marks
        // as "either" are not stereo bonds lost in reading: no warning.
        if matches!(
            d.reason,
            chematic_perception::EzDirectionRejectionReason::UnsupportedTopology
                | chematic_perception::EzDirectionRejectionReason::ExplicitlyUnspecified
        ) {
            continue;
        }
        issues.push(warn(
            "ez_bond_rejected",
            format!(
                "double-bond geometry at bond {} ignored: {:?}",
                d.bond.0, d.reason
            ),
            Vec::new(),
            vec![d.bond.0 as usize],
        ));
    }
    for d in &record.stereo3d_diagnostics {
        issues.push(warn(
            "geometry_mismatch",
            format!("{d:?}"),
            Vec::new(),
            Vec::new(),
        ));
    }
    if !chemistry || record.mol.atom_count() == 0 {
        return;
    }
    match chematic_smiles::rdkit_detect_chemistry_problems(&record.mol) {
        Ok(problems) => {
            for p in problems {
                let code = match p.kind.as_str() {
                    "AtomValenceException" => "invalid_valence",
                    _ => "kekulization_failure",
                };
                issues.push(SdfIssue {
                    severity: SdfIssueSeverity::Error,
                    code,
                    detail: None,
                    message: p.message,
                    line: None,
                    atoms: p.atoms,
                    bonds: Vec::new(),
                });
            }
        }
        Err(chematic_smiles::RdkitSmilesError::Sanitization(message)) => issues.push(SdfIssue {
            severity: SdfIssueSeverity::Error,
            code: "invalid_valence",
            detail: None,
            message,
            line: None,
            atoms: Vec::new(),
            bonds: Vec::new(),
        }),
        Err(error) => issues.push(SdfIssue {
            severity: SdfIssueSeverity::Error,
            code: "unsupported_feature",
            detail: None,
            message: match error {
                chematic_smiles::RdkitSmilesError::Unsupported(message) => message,
                other => other.to_string(),
            },
            line: None,
            atoms: Vec::new(),
            bonds: Vec::new(),
        }),
    }
}

impl<R: BufRead> Iterator for SdfValidator<R> {
    type Item = ValidatedSdfRecord;

    fn next(&mut self) -> Option<ValidatedSdfRecord> {
        loop {
            if self.done {
                return self.held.take();
            }
            let start = self.offset;
            let start_line = self.line;
            let block = match self.read_block() {
                Ok(Some(block)) => block,
                Ok(None) => {
                    self.done = true;
                    if !self.prefix.is_empty() {
                        // Blank text with no record after it.
                        match &mut self.held {
                            Some(held) => held.raw.append(&mut self.prefix),
                            None => self.prefix.clear(),
                        }
                    }
                    continue;
                }
                Err(error) => {
                    self.io_error = Some(error);
                    self.done = true;
                    continue;
                }
            };
            self.offset += block.bytes.len() as u64;
            self.line += block.lines;
            if block.bytes.iter().all(u8::is_ascii_whitespace) {
                // Blank text: attach to the previous record, or keep it for
                // the next one when there is none.
                match &mut self.held {
                    Some(held) => held.raw.extend_from_slice(&block.bytes),
                    None => self.prefix.extend_from_slice(&block.bytes),
                }
                continue;
            }
            let raw_start = start - self.prefix.len() as u64;
            let first_line = start_line - count_lines(&self.prefix);
            let record = self.validate_block(block, raw_start, first_line);
            if let Some(previous) = self.held.replace(record) {
                return Some(previous);
            }
        }
    }
}

/// Discard the first `n` decoded bytes of `reader` (to resume from a
/// [`SdfCheckpoint`] on a stream that cannot seek, such as gzip).
pub fn skip_decoded_bytes<R: std::io::Read>(reader: &mut R, n: u64) -> std::io::Result<()> {
    let copied = std::io::copy(
        &mut std::io::Read::take(&mut *reader, n),
        &mut std::io::sink(),
    )?;
    if copied < n {
        return Err(std::io::Error::new(
            std::io::ErrorKind::UnexpectedEof,
            format!("input ends at byte {copied}, before the checkpoint offset {n}"),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests;
