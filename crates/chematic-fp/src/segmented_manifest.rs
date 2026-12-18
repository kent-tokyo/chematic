//! Bind an ordered set of snapshot segments to their verified bytes and IDs.
//!
//! A manifest is an integrity record, not a signature. Store it in trusted
//! storage: an attacker who can replace the manifest can authorize other data.
use super::{SegmentedScanOptions, SegmentedScanReport, scan_segments};
use crate::bitvec::BitVec2048;
use crate::search::FpType;
use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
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
            if let Some(expected) = &self.expected {
                if self.bytes != expected.bytes
                    || self.hash.clone().finalize().as_slice() != expected.sha256
                {
                    return Err(invalid("segment differs from manifest"));
                }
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
    for path in paths {
        let mut input = HashReader {
            inner: BufReader::new(File::open(path)?),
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
        )?;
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
    if result
        .segment_lengths
        .iter()
        .zip(&manifest.segments)
        .any(|(length, identity)| u64::try_from(*length).ok() != Some(identity.entries))
    {
        return Err(invalid("segment count differs from manifest"));
    }
    Ok(result)
}
