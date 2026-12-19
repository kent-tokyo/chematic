//! Bind an ordered set of snapshot segments to their verified bytes and IDs.
//!
//! A manifest is an integrity record, not a signature. Store it in trusted
//! storage: an attacker who can replace the manifest can authorize other data.
use super::{
    Hit, SegmentedQueryReport, SegmentedScanOptions, SegmentedScanReport, merge_hits,
    scan_segments, validate_scan_options,
};
use crate::bitvec::BitVec2048;
use crate::search::FpType;
use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SegmentIdentity {
    pub entries: u64,
    pub bytes: u64,
    pub sha256: [u8; 32],
}

/// Ordered segment identity. This data must itself come from a trusted source.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SegmentManifest {
    pub version: u8,
    pub profile: String,
    pub segments: Vec<SegmentIdentity>,
}

fn invalid(s: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}
fn profile_name(p: FpType) -> &'static str {
    match p {
        FpType::Ecfp4 => "ecfp4",
        FpType::Ecfp6 => "ecfp6",
        FpType::Ecfp4Chiral => "ecfp4_chiral",
        FpType::Fcfp4 => "fcfp4",
        FpType::Maccs => "maccs",
        FpType::TopoPath => "topo_path",
        FpType::RdkitEcfp4 => "rdkit_ecfp4",
    }
}

struct HashReader<R> {
    inner: R,
    hash: Sha256,
    bytes: u64,
    expected: Option<SegmentIdentity>,
}
impl<R: Read> Read for HashReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n == 0 && !buf.is_empty() {
            if let Some(expected) = &self.expected
                && (self.bytes != expected.bytes
                    || self.hash.clone().finalize().as_slice() != expected.sha256)
            {
                return Err(invalid("segment differs from manifest"));
            }
        } else {
            self.hash.update(&buf[..n]);
            self.bytes = self
                .bytes
                .checked_add(n as u64)
                .ok_or_else(|| invalid("segment size overflow"))?;
            if self.expected.as_ref().is_some_and(|e| self.bytes > e.bytes) {
                return Err(invalid("segment exceeds manifest length"));
            }
        }
        Ok(n)
    }
}

/// Read and verify each file once, recording its digest, length and entry
/// count in input order. Empty segment files are permitted if valid snapshots.
/// The caller persists the returned manifest in trusted storage.
pub fn build_segment_manifest<P: AsRef<Path>>(
    paths: &[P],
    profile: FpType,
    max_segments: usize,
    max_entries: usize,
) -> io::Result<SegmentManifest> {
    if paths.is_empty() || paths.len() > max_segments {
        return Err(invalid("segment count outside limit"));
    }
    let mut segments = Vec::new();
    segments
        .try_reserve_exact(paths.len())
        .map_err(|_| io::Error::other("cannot allocate segment manifest"))?;
    let mut total = 0usize;
    for (segment, path) in paths.iter().enumerate() {
        let mut input = HashReader {
            inner: BufReader::new(File::open(path).map_err(|error| {
                io::Error::new(error.kind(), format!("segment {segment}: {error}"))
            })?),
            hash: Sha256::new(),
            bytes: 0,
            expected: None,
        };
        let report = scan_snapshot(
            &mut input,
            profile,
            &BitVec2048::new(),
            SnapshotScanOptions {
                threshold: 1.0,
                k: 0,
                max_entries: max_entries - total,
                max_results: 0,
            },
        )
        .map_err(|error| io::Error::new(error.kind(), format!("segment {segment}: {error}")))?;
        total = total
            .checked_add(report.entries_scanned)
            .ok_or_else(|| invalid("entry count overflow"))?;
        segments.push(SegmentIdentity {
            entries: report.entries_scanned as u64,
            bytes: input.bytes,
            sha256: input.hash.finalize().into(),
        });
    }
    Ok(SegmentManifest {
        version: 1,
        profile: profile_name(profile).into(),
        segments,
    })
}

/// Search caller-supplied files in manifest order, verifying each complete
/// stream's digest, length, profile and count before returning any results.
/// This reads every segment; it does not authenticate the manifest or files.
pub fn scan_manifest_files<P: AsRef<Path>>(
    paths: &[P],
    manifest: &SegmentManifest,
    profile: FpType,
    queries: &[BitVec2048],
    options: SegmentedScanOptions,
) -> io::Result<SegmentedScanReport> {
    if manifest.version != 1
        || manifest.profile != profile_name(profile)
        || paths.is_empty()
        || paths.len() != manifest.segments.len()
        || paths.len() > options.max_segments
    {
        return Err(invalid("manifest does not match segment list or profile"));
    }
    let streams = paths
        .iter()
        .zip(&manifest.segments)
        .map(|(path, identity)| {
            Ok(HashReader {
                inner: BufReader::new(File::open(path)?),
                hash: Sha256::new(),
                bytes: 0,
                expected: Some(identity.clone()),
            })
        });
    let result = scan_segments(streams, profile, queries, options)?;
    for (segment, (length, identity)) in result
        .segment_lengths
        .iter()
        .zip(&manifest.segments)
        .enumerate()
    {
        if u64::try_from(*length).ok() != Some(identity.entries) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("segment {segment}: count differs from manifest"),
            ));
        }
    }
    Ok(result)
}

/// Search results for selected segments. IDs are offsets in the full ordered
/// manifest, not in the selected subset.
#[derive(Debug, Clone, PartialEq)]
pub struct SelectedSegmentReport {
    pub selected_segments: Vec<usize>,
    /// Entries read and validated in selected segments only.
    pub entries_verified: usize,
    /// Total declared by the trusted manifest, including unselected segments.
    pub declared_total_entries: usize,
    pub queries: Vec<SegmentedQueryReport>,
}

fn declared_segment_offsets(
    manifest: &SegmentManifest,
    max_entries: usize,
) -> io::Result<(Vec<usize>, usize)> {
    let mut offsets = Vec::new();
    offsets
        .try_reserve_exact(manifest.segments.len())
        .map_err(|_| io::Error::other("cannot allocate segment offsets"))?;
    let mut declared = 0usize;
    for segment in &manifest.segments {
        offsets.push(declared);
        let count = usize::try_from(segment.entries)
            .map_err(|_| invalid("segment count exceeds platform"))?;
        declared = declared
            .checked_add(count)
            .filter(|n| *n <= max_entries)
            .ok_or_else(|| invalid("declared entry count exceeds limit"))?;
    }
    Ok((offsets, declared))
}

/// Search selected segments without opening the others. Selection must be a
/// nonempty, strictly increasing list of indexes into `paths` and `manifest`.
/// Selected files are fully checked against the manifest; unselected files
/// are not accessed or verified. Global ID offsets depend on the trusted
/// manifest's declared counts, including those of unselected segments.
pub fn scan_manifest_selection<P: AsRef<Path>>(
    paths: &[P],
    manifest: &SegmentManifest,
    selected: &[usize],
    profile: FpType,
    queries: &[BitVec2048],
    options: SegmentedScanOptions,
) -> io::Result<SelectedSegmentReport> {
    validate_scan_options(queries.len(), &options)?;
    if manifest.version != 1
        || manifest.profile != profile_name(profile)
        || paths.is_empty()
        || paths.len() != manifest.segments.len()
        || paths.len() > options.max_segments
        || selected.is_empty()
        || selected.iter().any(|&id| id >= paths.len())
        || selected.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(invalid("invalid manifest or segment selection"));
    }
    let (offsets, declared) = declared_segment_offsets(manifest, options.max_entries)?;
    let mut heaps: Vec<BinaryHeap<Hit>> = Vec::new();
    heaps
        .try_reserve_exact(queries.len())
        .map_err(|_| io::Error::other("cannot allocate queries"))?;
    heaps.resize_with(queries.len(), BinaryHeap::new);
    let mut counts = vec![0usize; queries.len()];
    let mut verified = 0usize;
    for &segment in selected {
        let identity = &manifest.segments[segment];
        let input = HashReader {
            inner: BufReader::new(File::open(&paths[segment]).map_err(|error| {
                io::Error::new(error.kind(), format!("segment {segment}: {error}"))
            })?),
            hash: Sha256::new(),
            bytes: 0,
            expected: Some(identity.clone()),
        };
        let mut single_options = options;
        single_options.max_segments = 1;
        let result =
            scan_segments([Ok(input)], profile, queries, single_options).map_err(|error| {
                io::Error::new(error.kind(), format!("selected segment {segment}: {error}"))
            })?;
        if u64::try_from(result.entries_scanned).ok() != Some(identity.entries) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("segment {segment}: count differs from manifest"),
            ));
        }
        verified = verified
            .checked_add(result.entries_scanned)
            .ok_or_else(|| invalid("verified entry count overflow"))?;
        for (i, report) in result.queries.into_iter().enumerate() {
            counts[i] = counts[i]
                .checked_add(report.matching_count)
                .ok_or_else(|| invalid("match count overflow"))?;
            merge_hits(&mut heaps[i], report.hits, offsets[segment], options.k)?;
        }
    }
    let queries = heaps
        .into_iter()
        .zip(counts)
        .map(|(heap, matching_count)| {
            let mut hits: Vec<_> = heap.into_iter().map(|Hit(id, score)| (id, score)).collect();
            hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            SegmentedQueryReport {
                matching_count,
                hits,
            }
        })
        .collect();
    Ok(SelectedSegmentReport {
        selected_segments: selected.to_vec(),
        entries_verified: verified,
        declared_total_entries: declared,
        queries,
    })
}
