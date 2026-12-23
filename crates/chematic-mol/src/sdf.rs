//! SDF (Structure-Data File) reader.
//!
//! An SDF file contains one or more MOL V2000 or V3000 blocks separated by `$$$$`
//! delimiter lines. `SdfReader` ignores SD data fields; record readers retain
//! fields between `M  END` and `$$$$`.

use crate::error::MolParseError;
use crate::mol2000::{
    CoordinateDimension, GeometryRank, MolMetadata, Stereo3DDiagnostic, parse_mol, parse_mol_fast,
    read_mol_with_diagnostics,
};
use chematic_core::{Coords3D, Molecule};
use chematic_perception::{EzDirectionDiagnostic, StereoDiagnostic};

mod buffer;
mod compression;
mod dataset;
mod ensemble;
mod fields;
mod selection;
mod source;
pub use compression::{SdfCompression, SdfInput};
pub use dataset::{SdfDataset, SdfRecordMetadata};
pub use ensemble::{
    ConformerEnsemble, SdfEnsembleError, SdfEnsembleGroup, SdfEnsembleRecord, SdfEnsembleReport,
    read_sdf_conformer_ensembles, read_sdf_conformer_report, read_sdf_conformer_report_with_limits,
};
use fields::parse_sd_fields;
pub use selection::{SdfIndexedBatch, SdfSelectionError, SdfSelectionLimits};
pub use source::{
    SdfSourceLimits, SdfSourceSummary, roundtrip_sdf_source, roundtrip_sdf_source_with_limits,
    single_sdf_mol_block, single_sdf_mol_block_with_limits, single_sdf_record,
    validate_sdf_source_with_limits,
};

fn is_v3000_record(block: &str) -> bool {
    block
        .lines()
        .nth(3)
        .is_some_and(|line| line.trim_end().ends_with("V3000"))
}

// Search physical lines after the four-line MOL header. V2000 readers accept
// leading whitespace and trailing text on the terminator, while excluding the
// title/comment header and later SD values from consideration.
fn sdf_ctab_end(block: &str) -> Option<usize> {
    let mut end = 0;
    for (index, line) in block.split_inclusive('\n').enumerate() {
        end += line.len();
        if index >= 4 && line.trim_start().starts_with("M  END") {
            return Some(end);
        }
    }
    None
}
fn sdf_ctab(block: &str) -> &str {
    &block[..sdf_ctab_end(block).unwrap_or(block.len())]
}

fn read_sdf_mol_with_diagnostics(
    block: &str,
) -> Result<crate::mol2000::MolReadReport, MolParseError> {
    if is_v3000_record(block) {
        crate::mol3000::read_mol_v3000_with_diagnostics(sdf_ctab(block))
    } else {
        read_mol_with_diagnostics(block)
    }
}

/// Iterator over molecules in an SDF string.
///
/// Each call to `next()` returns the next `(Molecule, MolMetadata)` pair
/// parsed from the string, or the first `MolParseError` encountered.
/// Returns `None` when the entire input has been consumed.
pub struct SdfReader<'a> {
    remaining: &'a str,
    current_mol_num: usize,
    input_bytes: usize,
    limits: SdfParseLimits,
}

impl<'a> SdfReader<'a> {
    /// Create a new `SdfReader` over the given SDF string.
    pub fn new(input: &'a str) -> Self {
        Self::with_limits(input, SdfParseLimits::default())
    }

    /// Create an in-memory SDF reader with explicit resource limits.
    pub fn with_limits(input: &'a str, limits: SdfParseLimits) -> Self {
        Self {
            remaining: input,
            current_mol_num: 0,
            input_bytes: input.len(),
            limits,
        }
    }
}

impl<'a> Iterator for SdfReader<'a> {
    type Item = Result<(Molecule, MolMetadata), MolParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.remaining.is_empty() {
                return None;
            }
            if self.input_bytes > self.limits.max_input_bytes {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "input bytes",
                    actual: self.input_bytes,
                    limit: self.limits.max_input_bytes,
                }));
            }

            // A blank first line is a legal MOL name line (issue #171) -- do not
            // skip it. A genuinely empty gap between/after `$$$$` delimiters is
            // handled below without recursion so adversarial empty-record runs
            // cannot exhaust the stack.
            // Scan line by line so that a `$$$$` substring inside a data value
            // does not trigger a false match.  When the delimiter is found, the
            // mol block runs up to (but excluding) it, and the rest continues
            // after the delimiter line.  When EOF is reached without a delimiter,
            // the entire remainder is treated as a single mol block.
            let mut byte_offset = 0usize;
            let (end_byte, after_delim) = loop {
                let rest = &self.remaining[byte_offset..];
                match rest.find('\n') {
                    Some(nl) => {
                        let line = rest[..nl].trim_end_matches('\r');
                        if line.len() > self.limits.max_line_bytes {
                            self.remaining = "";
                            return Some(Err(MolParseError::ResourceLimit {
                                resource: "line bytes",
                                actual: line.len(),
                                limit: self.limits.max_line_bytes,
                            }));
                        }
                        if line == "$$$$" {
                            break (byte_offset, &self.remaining[byte_offset + nl + 1..]);
                        }
                        byte_offset += nl + 1;
                    }
                    None => {
                        let line = rest.trim_end_matches('\r');
                        if line.len() > self.limits.max_line_bytes {
                            self.remaining = "";
                            return Some(Err(MolParseError::ResourceLimit {
                                resource: "line bytes",
                                actual: line.len(),
                                limit: self.limits.max_line_bytes,
                            }));
                        }
                        if line == "$$$$" {
                            break (byte_offset, "");
                        }
                        break (self.remaining.len(), "");
                    }
                }
            };

            let mol_block = &self.remaining[..end_byte];
            self.remaining = after_delim;

            if mol_block.trim().is_empty() {
                continue;
            }
            if mol_block.len() > self.limits.max_record_bytes {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "record bytes",
                    actual: mol_block.len(),
                    limit: self.limits.max_record_bytes,
                }));
            }
            if self.current_mol_num >= self.limits.max_records {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "records",
                    actual: self.current_mol_num.saturating_add(1),
                    limit: self.limits.max_records,
                }));
            }
            self.current_mol_num += 1;
            return Some(if is_v3000_record(mol_block) {
                crate::mol3000::parse_mol_v3000(sdf_ctab(mol_block))
            } else {
                parse_mol(mol_block)
            });
        }
    }
}

/// Parse all molecules from an SDF string.
///
/// Stops and returns an error on the first parse failure.
pub fn parse_sdf(input: &str) -> Result<Vec<(Molecule, MolMetadata)>, MolParseError> {
    parse_sdf_with_limits(input, SdfParseLimits::default())
}

/// Parse all molecules from an SDF string with explicit resource limits.
///
/// This uses the same bounded record path as [`SdfFileReader`], while keeping
/// the compact `(Molecule, MolMetadata)` result of [`parse_sdf`].
pub fn parse_sdf_with_limits(
    input: &str,
    limits: SdfParseLimits,
) -> Result<Vec<(Molecule, MolMetadata)>, MolParseError> {
    use std::io::{BufReader, Cursor};

    SdfFileReader::with_limits(BufReader::new(Cursor::new(input.as_bytes())), limits)
        .map(|result| result.map(|record| (record.mol, record.meta)))
        .collect()
}

// ---------------------------------------------------------------------------
// SdfRecord — molecule + SD data fields
// ---------------------------------------------------------------------------

/// A fully-parsed SDF record: molecule, metadata, 2D coordinates, and SD properties.
///
/// `SdfRecordReader` yields one `SdfRecord` per molecule in an SDF string.
/// The `properties` map corresponds to `> <FieldName>` data blocks.
pub struct SdfRecord {
    /// Parsed molecule (heavy atoms only, no explicit H).
    pub mol: Molecule,
    /// Metadata from the three-line MOL header (name, comment).
    pub meta: MolMetadata,
    /// 2D atom coordinates in Å, indexed by atom position.
    /// Empty when the MOL block contains no coordinate data.
    pub coords: Vec<(f64, f64)>,
    /// SD data fields.  Keys are field names; values are field content.
    /// Multi-line values are joined with `\n`.
    pub properties: std::collections::HashMap<String, String>,
    /// Rejected wedge/hash stereocenters from this record (see
    /// [`chematic_perception::StereoDiagnostic`]). Empty unless a wedge/hash
    /// bond was present at some center and got rejected.
    pub stereo_diagnostics: Vec<StereoDiagnostic>,
    /// Rejected stereogenic double bonds from this record (see
    /// [`chematic_perception::EzDirectionDiagnostic`]). Empty unless a
    /// stereogenic double bond's direction was rejected.
    pub ez_diagnostics: Vec<EzDirectionDiagnostic>,
    /// Real 3D coordinates, `Some` exactly when the record's atom block has
    /// non-(near-)zero z values -- see [`crate::mol2000::MolReadReport::conformer`].
    pub conformer: Option<Coords3D>,
    /// The record's own header-declared dimensionality (line 2's "2D"/"3D"
    /// tag). `Unknown` is the common case -- most writers never populate it.
    pub coordinate_dimension: CoordinateDimension,
    /// What the record's actual coordinates look like, independent of
    /// `coordinate_dimension` -- see [`crate::mol2000::GeometryRank`].
    pub geometry_rank: GeometryRank,
    /// 3D-geometry-related diagnostics for this record (dimension-vs-geometry
    /// mismatches, wedge-vs-3D-geometry parity conflicts). See
    /// [`crate::mol2000::Stereo3DDiagnostic`] -- empty does not mean
    /// "verified correct", it means nothing was declared to check.
    pub stereo3d_diagnostics: Vec<Stereo3DDiagnostic>,
}

/// Iterator over SDF records that also captures SD data fields.
///
/// Unlike [`SdfReader`], this iterator yields [`SdfRecord`] values so that
/// callers can access per-molecule properties (e.g. activity values, MW, etc.).
pub struct SdfRecordReader<'a> {
    remaining: &'a str,
    input_bytes: usize,
    records_read: usize,
    limits: SdfParseLimits,
}

impl<'a> SdfRecordReader<'a> {
    /// Create a new reader over the given SDF string.
    pub fn new(input: &'a str) -> Self {
        Self::with_limits(input, SdfParseLimits::default())
    }

    /// Create a record reader with explicit input, line, record-size, and
    /// record-count limits.
    pub fn with_limits(input: &'a str, limits: SdfParseLimits) -> Self {
        Self {
            remaining: input,
            input_bytes: input.len(),
            records_read: 0,
            limits,
        }
    }
}

impl<'a> Iterator for SdfRecordReader<'a> {
    type Item = Result<SdfRecord, MolParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.input_bytes > self.limits.max_input_bytes {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "input bytes",
                    actual: self.input_bytes,
                    limit: self.limits.max_input_bytes,
                }));
            }
            // A blank first line is a legal MOL name line (issue #171) -- do not
            // skip it. A genuinely empty gap between/after `$$$$` delimiters is
            // already handled below via `block.trim().is_empty()`.
            if self.remaining.is_empty() {
                return None;
            }

            // Scan to find the $$$$ delimiter (line-by-line to avoid false matches).
            let mut byte_offset = 0usize;
            let (end_byte, after_delim) = loop {
                let rest = &self.remaining[byte_offset..];
                match rest.find('\n') {
                    Some(nl) => {
                        let line = rest[..nl].trim_end_matches('\r');
                        if line.len() > self.limits.max_line_bytes {
                            self.remaining = "";
                            return Some(Err(MolParseError::ResourceLimit {
                                resource: "line bytes",
                                actual: line.len(),
                                limit: self.limits.max_line_bytes,
                            }));
                        }
                        if line == "$$$$" {
                            break (byte_offset, &self.remaining[byte_offset + nl + 1..]);
                        }
                        byte_offset += nl + 1;
                    }
                    None => {
                        if rest.trim_end_matches('\r') == "$$$$" {
                            break (byte_offset, "");
                        }
                        if rest.trim_end_matches('\r').len() > self.limits.max_line_bytes {
                            self.remaining = "";
                            return Some(Err(MolParseError::ResourceLimit {
                                resource: "line bytes",
                                actual: rest.trim_end_matches('\r').len(),
                                limit: self.limits.max_line_bytes,
                            }));
                        }
                        break (self.remaining.len(), "");
                    }
                }
            };

            let block = &self.remaining[..end_byte];
            self.remaining = after_delim;

            if block.trim().is_empty() {
                continue;
            }

            if block.len() > self.limits.max_record_bytes {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "record bytes",
                    actual: block.len(),
                    limit: self.limits.max_record_bytes,
                }));
            }
            if self.records_read >= self.limits.max_records {
                self.remaining = "";
                return Some(Err(MolParseError::ResourceLimit {
                    resource: "records",
                    actual: self.records_read.saturating_add(1),
                    limit: self.limits.max_records,
                }));
            }
            self.records_read += 1;

            // Parse molecule + 2D coordinates + stereo diagnostics.
            let report = match read_sdf_mol_with_diagnostics(block) {
                Ok(report) => report,
                Err(e) => return Some(Err(e)),
            };

            // Extract data fields from the part after "M  END".
            let data_part = sdf_ctab_end(block).map(|pos| &block[pos..]).unwrap_or("");
            let properties = parse_sd_fields(data_part);

            return Some(Ok(SdfRecord {
                mol: report.mol,
                meta: report.metadata,
                coords: report.coords,
                properties,
                stereo_diagnostics: report.stereo_diagnostics,
                ez_diagnostics: report.ez_diagnostics,
                conformer: report.conformer,
                coordinate_dimension: report.coordinate_dimension,
                geometry_rank: report.geometry_rank,
                stereo3d_diagnostics: report.stereo3d_diagnostics,
            }));
        }
    }
}

// ---------------------------------------------------------------------------
// SdfFileReader — streaming reader for file-backed SDF
// ---------------------------------------------------------------------------

/// Streaming SDF iterator over any [`std::io::BufRead`] source.
///
/// Unlike [`SdfRecordReader`] (which requires the entire file in memory as a
/// `&str`), `SdfFileReader` reads one MOL block at a time, suitable for large
/// SDF files.  IO errors are surfaced as [`MolParseError::Io`]; molecule parse
/// errors are returned as `Err` items so the caller can decide to skip or stop.
pub struct SdfFileReader<R: std::io::BufRead> {
    reader: R,
    block: Vec<u8>,
    done: bool,
    limits: SdfParseLimits,
    bytes_read: usize,
    records_read: usize,
    diagnostics: bool,
}

/// Resource limits for in-memory and streaming SDF input.
#[derive(Debug, Clone, Copy)]
pub struct SdfParseLimits {
    /// Maximum bytes read from the source.
    pub max_input_bytes: usize,
    /// Maximum bytes in one MOL/data record.
    pub max_record_bytes: usize,
    /// Maximum bytes in one physical input line.
    pub max_line_bytes: usize,
    /// Maximum non-empty records yielded.
    pub max_records: usize,
}

impl Default for SdfParseLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_record_bytes: 16 << 20,
            max_line_bytes: 16 << 20,
            max_records: 100_000,
        }
    }
}

impl<R: std::io::BufRead> SdfFileReader<R> {
    /// Wrap any `BufRead` source (e.g. `BufReader<File>`).
    pub fn new(reader: R) -> Self {
        Self::with_limits(reader, SdfParseLimits::default())
    }

    /// Wrap a `BufRead` source and enforce input, record-size, and record-count limits.
    pub fn with_limits(reader: R, limits: SdfParseLimits) -> Self {
        Self::with_limits_and_diagnostics(reader, limits, true)
    }

    /// Wrap a source using the lightweight SDMolSupplier-compatible path.
    ///
    /// This parses the molecule graph and SD properties but skips optional
    /// wedge/E-Z/3D diagnostics. It is appropriate when the caller needs the
    /// structure, not the loss-preserving diagnostic report. The default
    /// [`Self::new`] path remains diagnostic-complete.
    pub fn fast(reader: R) -> Self {
        Self::with_limits_and_diagnostics(reader, SdfParseLimits::default(), false)
    }

    fn with_limits_and_diagnostics(reader: R, limits: SdfParseLimits, diagnostics: bool) -> Self {
        Self {
            reader,
            block: Vec::new(),
            done: false,
            limits,
            bytes_read: 0,
            records_read: 0,
            diagnostics,
        }
    }

    fn fill_next_block(&mut self) -> Result<bool, MolParseError> {
        self.block.clear();
        // The complete-buffer path needs no owned record storage.
        self.block.reserve(2048);
        loop {
            let line_start = self.block.len();
            let bytes = self
                .reader
                .read_until(b'\n', &mut self.block)
                .map_err(|error| MolParseError::Io(error.to_string()))?;
            if bytes == 0 {
                self.done = true;
                return Ok(!self.block.iter().all(u8::is_ascii_whitespace));
            }
            let line = &self.block[line_start..];
            if line.len() > self.limits.max_line_bytes {
                return Err(MolParseError::ResourceLimit {
                    resource: "line bytes",
                    actual: line.len(),
                    limit: self.limits.max_line_bytes,
                });
            }
            self.bytes_read = self.bytes_read.saturating_add(line.len());
            if self.bytes_read > self.limits.max_input_bytes {
                return Err(MolParseError::ResourceLimit {
                    resource: "input bytes",
                    actual: self.bytes_read,
                    limit: self.limits.max_input_bytes,
                });
            }
            let trimmed = line.strip_suffix(b"\n").unwrap_or(line);
            let trimmed = trimmed.strip_suffix(b"\r").unwrap_or(trimmed);
            if trimmed == b"$$$$" {
                self.block.truncate(line_start);
                return Ok(true);
            }
        }
    }

    fn validate_record_limits(&mut self) -> Result<(), MolParseError> {
        if self.block.len() > self.limits.max_record_bytes {
            return Err(MolParseError::ResourceLimit {
                resource: "record bytes",
                actual: self.block.len(),
                limit: self.limits.max_record_bytes,
            });
        }
        if self.records_read >= self.limits.max_records {
            return Err(MolParseError::ResourceLimit {
                resource: "records",
                actual: self.records_read.saturating_add(1),
                limit: self.limits.max_records,
            });
        }
        self.records_read += 1;
        Ok(())
    }

    fn parse_block(bytes: &[u8], diagnostics: bool) -> Result<SdfRecord, MolParseError> {
        let block =
            std::str::from_utf8(bytes).map_err(|error| MolParseError::Io(error.to_string()))?;
        let data_part = sdf_ctab_end(block)
            .map(|position| &block[position..])
            .unwrap_or("");
        let properties = parse_sd_fields(data_part);
        if !diagnostics {
            let (mol, meta) = if is_v3000_record(block) {
                crate::mol3000::parse_mol_v3000(sdf_ctab(block))?
            } else {
                parse_mol_fast(block)?
            };
            return Ok(SdfRecord {
                mol,
                meta,
                coords: Vec::new(),
                properties,
                stereo_diagnostics: Vec::new(),
                ez_diagnostics: Vec::new(),
                conformer: None,
                coordinate_dimension: CoordinateDimension::Unknown,
                geometry_rank: GeometryRank::Indeterminate,
                stereo3d_diagnostics: Vec::new(),
            });
        }
        let report = read_sdf_mol_with_diagnostics(block)?;
        Ok(SdfRecord {
            mol: report.mol,
            meta: report.metadata,
            coords: report.coords,
            properties,
            stereo_diagnostics: report.stereo_diagnostics,
            ez_diagnostics: report.ez_diagnostics,
            conformer: report.conformer,
            coordinate_dimension: report.coordinate_dimension,
            geometry_rank: report.geometry_rank,
            stereo3d_diagnostics: report.stereo3d_diagnostics,
        })
    }
}

impl<R: std::io::BufRead> Iterator for SdfFileReader<R> {
    type Item = Result<SdfRecord, MolParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_with(Self::parse_block)
    }
}

/// One complete SDF record's text, framed and limit-checked by
/// [`SdfFileReader::next_raw`] but not yet parsed.
///
/// [`Self::parse`] gives exactly the item [`SdfFileReader`]'s iterator would
/// have yielded for the same record, so framing can stay sequential while
/// records are parsed on several threads.
#[derive(Debug, Clone)]
pub struct SdfRawRecord {
    bytes: Vec<u8>,
    diagnostics: bool,
}

impl SdfRawRecord {
    /// Number of framed source bytes, before parsing.
    pub fn len_bytes(&self) -> usize {
        self.bytes.len()
    }

    /// Parse the record as the reader that framed it would have.
    pub fn parse(&self) -> Result<SdfRecord, MolParseError> {
        SdfFileReader::<std::io::Empty>::parse_block(&self.bytes, self.diagnostics)
    }
}

impl<R: std::io::BufRead> SdfFileReader<R> {
    /// Frame the next record without parsing it.
    ///
    /// Yields the same sequence as the iterator, with each `Ok` record left
    /// as an [`SdfRawRecord`]: I/O and resource-limit errors appear at the
    /// same position and end the stream, and parse errors surface from
    /// [`SdfRawRecord::parse`].
    pub fn next_raw(&mut self) -> Option<Result<SdfRawRecord, MolParseError>> {
        self.next_with(|bytes, diagnostics| {
            Ok(SdfRawRecord {
                bytes: bytes.to_vec(),
                diagnostics,
            })
        })
    }

    fn next_with<T>(
        &mut self,
        finish: impl FnOnce(&[u8], bool) -> Result<T, MolParseError>,
    ) -> Option<Result<T, MolParseError>> {
        if self.done {
            return None;
        }
        let mut finish = Some(finish);
        if let Some(record) = self.next_buffered(&mut finish) {
            return Some(record);
        }
        let finish = finish.expect("buffered path consumes the finisher only when it returns");
        loop {
            match self.fill_next_block() {
                Ok(false) => return None,
                Ok(true) if self.block.iter().all(u8::is_ascii_whitespace) => continue,
                Ok(true) => break,
                Err(error) => {
                    self.done = true;
                    return Some(Err(error));
                }
            }
        }
        if let Err(error) = self.validate_record_limits() {
            self.done = true;
            return Some(Err(error));
        }
        Some(finish(&self.block, self.diagnostics))
    }
}

// SdfBatchReader — bounded pull-based batches

/// One bounded, input-ordered batch from [`SdfBatchReader`].
///
/// Parse failures stay in their input position instead of being silently
/// discarded. This makes a batch safe to hand to a downstream worker while
/// retaining enough information to build a resumable partial-result record.
pub struct SdfBatch {
    /// Zero-based batch sequence number.
    pub sequence: usize,
    /// Records in source order. `Err` entries are malformed or resource-limit
    /// records; later records may still be present when the reader can safely
    /// continue.
    pub records: Vec<Result<SdfRecord, MolParseError>>,
}

impl SdfBatch {
    /// Number of records, including rejected records, in this batch.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Whether this batch contains no records.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }
}

/// Deterministic progress snapshot for a bounded SDF batch stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct SdfBatchProgress {
    /// Version of this progress JSON contract.
    pub schema_version: u32,
    /// `running`, `complete`, or `cancelled`.
    pub status: &'static str,
    pub batch_size: usize,
    /// Number of source records emitted, including rejected records.
    pub records_emitted: usize,
    pub batches_emitted: usize,
}

/// Pull-based bounded batch reader over any [`std::io::BufRead`] source.
///
/// Each call to [`Iterator::next`] reads at most `batch_size` records and
/// retains source order. Because the consumer pulls the next batch, this is a
/// natural backpressure boundary: no background worker or unbounded queue is
/// created. Call [`Self::cancel`] to stop at the next batch boundary.
pub struct SdfBatchReader<R: std::io::BufRead> {
    inner: SdfFileReader<R>,
    batch_size: usize,
    cancelled: bool,
    exhausted: bool,
    records_emitted: usize,
    batches_emitted: usize,
}

impl<R: std::io::BufRead> SdfBatchReader<R> {
    /// Construct a batch reader using the default SDF limits and diagnostics.
    ///
    /// # Panics
    ///
    /// Panics when `batch_size` is zero. Use a positive, caller-controlled
    /// size so memory remains bounded by the batch and one parsed record.
    pub fn new(reader: R, batch_size: usize) -> Self {
        assert!(batch_size > 0, "batch_size must be greater than zero");
        Self::with_limits(reader, batch_size, SdfParseLimits::default())
    }

    /// Construct a batch reader with explicit input and record limits.
    pub fn with_limits(reader: R, batch_size: usize, limits: SdfParseLimits) -> Self {
        assert!(batch_size > 0, "batch_size must be greater than zero");
        Self {
            inner: SdfFileReader::with_limits(reader, limits),
            batch_size,
            cancelled: false,
            exhausted: false,
            records_emitted: 0,
            batches_emitted: 0,
        }
    }

    /// Construct a batch reader using the lightweight parsing path.
    pub fn fast(reader: R, batch_size: usize) -> Self {
        assert!(batch_size > 0, "batch_size must be greater than zero");
        Self {
            inner: SdfFileReader::fast(reader),
            batch_size,
            cancelled: false,
            exhausted: false,
            records_emitted: 0,
            batches_emitted: 0,
        }
    }

    /// Stop reading before the next batch is started.
    pub fn cancel(&mut self) {
        self.cancelled = true;
    }

    /// Return whether cancellation has been requested.
    pub fn is_cancelled(&self) -> bool {
        self.cancelled
    }

    /// Return deterministic progress suitable for a resumable manifest.
    pub fn progress(&self) -> SdfBatchProgress {
        SdfBatchProgress {
            schema_version: 1,
            status: if self.cancelled {
                "cancelled"
            } else if self.exhausted {
                "complete"
            } else {
                "running"
            },
            batch_size: self.batch_size,
            records_emitted: self.records_emitted,
            batches_emitted: self.batches_emitted,
        }
    }

    /// Serialize [`Self::progress`] as stable JSON.
    pub fn manifest_json(&self) -> String {
        serde_json::to_string(&self.progress()).expect("SDF progress is serializable")
    }
}

impl<R: std::io::BufRead> Iterator for SdfBatchReader<R> {
    type Item = SdfBatch;

    fn next(&mut self) -> Option<Self::Item> {
        if self.cancelled || self.exhausted {
            return None;
        }

        let mut records = Vec::with_capacity(self.batch_size);
        while records.len() < self.batch_size {
            match self.inner.next() {
                Some(record) => records.push(record),
                None => {
                    self.exhausted = true;
                    break;
                }
            }
        }

        if records.is_empty() {
            return None;
        }

        let sequence = self.batches_emitted;
        self.records_emitted += records.len();
        self.batches_emitted += 1;
        Some(SdfBatch { sequence, records })
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
#[path = "sdf_tests.rs"]
mod tests;
