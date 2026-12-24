//! Version-bound streaming persistence for prepared fingerprints.
use std::io::{self, Read, Write};

use sha2::{Digest, Sha256};

use super::{BitVec2048, FpType, PopulationSortedFingerprintIndex, PreparedFingerprintIndex};

const MAGIC: &[u8; 8] = b"CHFPIDX1";
const PORTABLE_MAGIC: &[u8; 8] = b"CHFPIDX2";
// Same header as CHFPIDX2; rows may also store bit positions as one-byte gaps.
const COMPACT_MAGIC: &[u8; 8] = b"CHFPIDX3";
/// Longest encoded CHFPIDX2 or CHFPIDX3 row, including its tag.
const MAX_ROW_BYTES: usize = 257;

fn is_portable_magic(magic: &[u8; 8]) -> bool {
    magic == PORTABLE_MAGIC || magic == COMPACT_MAGIC
}

/// Append the tag-2 row for `fp` to `row`: a bit count, then for each set bit
/// the number of clear bits since the previous one (255 means "add 255 and
/// read on"). Returns `false` when the dense row is not longer.
fn encode_gaps(fp: &BitVec2048, row: &mut [u8; MAX_ROW_BYTES], len: &mut usize) -> bool {
    let Ok(bits) = u8::try_from(fp.popcount()) else {
        return false;
    };
    row[0] = 2;
    row[1] = bits;
    let mut end = 2;
    let mut next = 0usize;
    for (byte_index, &byte) in fp.to_le_bytes().iter().enumerate() {
        let mut remaining = byte;
        while remaining != 0 {
            let bit = byte_index * 8 + remaining.trailing_zeros() as usize;
            let mut gap = bit - next;
            loop {
                if end == MAX_ROW_BYTES - 1 {
                    return false;
                }
                row[end] = gap.min(255) as u8;
                end += 1;
                if gap < 255 {
                    break;
                }
                gap -= 255;
            }
            next = bit + 1;
            remaining &= remaining - 1;
        }
    }
    *len = end;
    true
}

fn read_gap_row<R: Read>(input: &mut R, hash: &mut Sha256) -> io::Result<BitVec2048> {
    let invalid = || {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid gap fingerprint position",
        )
    };
    let mut byte = [0u8; 1];
    read_hashed(input, hash, &mut byte)?;
    let mut fp = BitVec2048::new();
    let mut next = 0usize;
    for _ in 0..byte[0] {
        loop {
            read_hashed(input, hash, &mut byte)?;
            next += usize::from(byte[0]);
            if next >= 2048 {
                return Err(invalid());
            }
            if byte[0] != 255 {
                break;
            }
        }
        fp.set(next);
        next += 1;
    }
    Ok(fp)
}
// This identifies the 1.3.9 implementations of the seven profiles. A change
// to generated bits, interpretation, or query semantics MUST receive a new
// identifier, even if the snapshot encoding remains unchanged.
const ALGORITHM_EPOCH_1_3_9: u32 = 0x0001_0309;

/// Unverified metadata declared in a CHFPIDX1 or CHFPIDX2 snapshot header.
///
/// Header inspection does not validate the checksum or read fingerprint data.
/// Do not trust these values until the complete snapshot has been verified.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnapshotHeader {
    /// On-disk encoding version, independent of the package version.
    pub format_version: u8,
    /// Version of the crate that created this legacy snapshot.
    pub producer_version: String,
    /// Algorithm compatibility epoch for CHFPIDX2, absent in CHFPIDX1.
    pub algorithm_epoch: Option<u32>,
    /// Declared fingerprint profile. Query fingerprints must use the same profile.
    pub profile: FpType,
    /// Number of fingerprints declared in the header.
    pub entries: u64,
    /// Whether the current reader accepts the declared compatibility metadata.
    /// A true value does not mean that the file is valid or authenticated.
    pub version_compatible: bool,
}

/// Inspect the header of a fingerprint snapshot without allocating index data.
///
/// Consumes only the header from `input`. The returned data is unverified and
/// must not be used as evidence that the file is complete, uncorrupted, or safe.
/// Complete verification is performed by `PreparedFingerprintIndex::read_snapshot`.
pub fn inspect_snapshot_header<R: Read>(mut input: R) -> io::Result<SnapshotHeader> {
    let mut magic = [0; 8];
    input.read_exact(&mut magic)?;
    if &magic != MAGIC && !is_portable_magic(&magic) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid fingerprint snapshot magic",
        ));
    }
    let mut byte = [0; 1];
    input.read_exact(&mut byte)?;
    let mut version = vec![0; byte[0] as usize];
    input.read_exact(&mut version)?;
    let legacy_compatible = version == env!("CARGO_PKG_VERSION").as_bytes();
    let producer_version = String::from_utf8(version).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid snapshot producer version",
        )
    })?;
    input.read_exact(&mut byte)?;
    let profile = profile_from_id(byte[0])?;
    let algorithm_epoch = if is_portable_magic(&magic) {
        let mut epoch = [0; 4];
        input.read_exact(&mut epoch)?;
        Some(u32::from_le_bytes(epoch))
    } else {
        None
    };
    let version_compatible = match algorithm_epoch {
        Some(epoch) => epoch == ALGORITHM_EPOCH_1_3_9,
        None => legacy_compatible,
    };
    let mut count = [0; 8];
    input.read_exact(&mut count)?;
    Ok(SnapshotHeader {
        format_version: match &magic {
            COMPACT_MAGIC => 3,
            PORTABLE_MAGIC => 2,
            _ => 1,
        },
        producer_version,
        algorithm_epoch,
        profile,
        entries: u64::from_le_bytes(count),
        version_compatible,
    })
}

/// Verify and migrate a compatible CHFPIDX1 stream to CHFPIDX2.
///
/// The legacy input must have been produced by this exact crate version, since
/// CHFPIDX1 does not contain an algorithm epoch. Reads and validates the whole
/// source before writing any output. The destination may be partially written
/// if writing fails; callers publishing files should use an atomic replacement.
/// Memory use is proportional to the number of fingerprints. External IDs and
/// molecules are not included in either format.
pub fn migrate_legacy_snapshot<R: Read, W: Write>(
    mut input: R,
    output: W,
    max_entries: usize,
) -> io::Result<()> {
    let mut magic = [0; 8];
    input.read_exact(&mut magic)?;
    if &magic != MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected CHFPIDX1 legacy snapshot",
        ));
    }
    let stream = std::io::Cursor::new(magic).chain(input);
    let index = PreparedFingerprintIndex::read_snapshot(stream, max_entries)?;
    index.write_portable_snapshot(output)
}

/// Evidence that one legacy snapshot matched an index rebuilt by this algorithm.
///
/// Store this record in trusted storage. The checksum binds the complete legacy
/// snapshot bytes but is not a signature. A forged record can authorize an
/// incompatible snapshot. External identifiers are not part of the snapshot.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LegacySnapshotReceipt {
    format: u8,
    algorithm_epoch: u32,
    producer_version: String,
    profile_id: u8,
    entries: u64,
    content_sha256: [u8; 32],
}

/// Verify a CHFPIDX1 snapshot against a freshly rebuilt current index.
///
/// Every stored fingerprint must match the corresponding rebuilt fingerprint
/// byte for byte, and the profile, count, checksum and end of stream must
/// match. This permits safe, data-specific migration across producer versions
/// without asserting that the versions are universally compatible. The caller
/// must rebuild `expected` using the same ordered input and retain external IDs.
/// The returned producer version is reported only after verification succeeds.
/// Checksums do not authenticate the file or its claimed provenance.
pub fn certify_legacy_snapshot_against<R: Read>(
    mut input: R,
    expected: &PreparedFingerprintIndex,
    max_entries: usize,
) -> io::Result<LegacySnapshotReceipt> {
    let mut hash = Sha256::new();
    let mut magic = [0u8; 8];
    read_hashed(&mut input, &mut hash, &mut magic)?;
    if &magic != MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected CHFPIDX1 legacy snapshot",
        ));
    }
    let mut byte = [0u8; 1];
    read_hashed(&mut input, &mut hash, &mut byte)?;
    let mut version = vec![0u8; byte[0] as usize];
    read_hashed(&mut input, &mut hash, &mut version)?;
    let version = String::from_utf8(version).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid snapshot producer version",
        )
    })?;
    read_hashed(&mut input, &mut hash, &mut byte)?;
    if profile_from_id(byte[0])? != expected.fp_type {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fingerprint profile differs from rebuilt index",
        ));
    }
    let mut count = [0u8; 8];
    read_hashed(&mut input, &mut hash, &mut count)?;
    let count = usize::try_from(u64::from_le_bytes(count)).map_err(|_| {
        io::Error::new(io::ErrorKind::InvalidData, "fingerprint count is too large")
    })?;
    if count > max_entries || count != expected.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fingerprint count differs from rebuilt index or exceeds limit",
        ));
    }
    let mut bytes = [0u8; 256];
    for (i, fingerprint) in expected.fingerprints.iter().enumerate() {
        read_hashed(&mut input, &mut hash, &mut bytes)?;
        if bytes != fingerprint.to_le_bytes() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("fingerprint differs at input index {i}"),
            ));
        }
    }
    let mut checksum = [0u8; 32];
    input.read_exact(&mut checksum)?;
    if checksum.as_slice() != hash.finalize().as_slice() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fingerprint snapshot checksum mismatch",
        ));
    }
    let mut extra = [0u8; 1];
    loop {
        match input.read(&mut extra) {
            Ok(0) => break,
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "trailing fingerprint snapshot data",
                ));
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(LegacySnapshotReceipt {
        format: 1,
        algorithm_epoch: ALGORITHM_EPOCH_1_3_9,
        producer_version: version,
        profile_id: profile_id(expected.fp_type),
        entries: count as u64,
        content_sha256: checksum,
    })
}

/// Verify a legacy snapshot and return its declared producer version.
pub fn verify_legacy_snapshot_against<R: Read>(
    input: R,
    expected: &PreparedFingerprintIndex,
    max_entries: usize,
) -> io::Result<String> {
    Ok(certify_legacy_snapshot_against(input, expected, max_entries)?.producer_version)
}

/// Migrate a legacy snapshot only after verifying every fingerprint against a
/// freshly rebuilt index. No output is written until input validation succeeds.
/// An output I/O failure may leave partial data. Publish files atomically.
pub fn migrate_legacy_snapshot_against<R: Read, W: Write>(
    input: R,
    output: W,
    expected: &PreparedFingerprintIndex,
    max_entries: usize,
) -> io::Result<String> {
    let version = verify_legacy_snapshot_against(input, expected, max_entries)?;
    expected.write_portable_snapshot(output)?;
    Ok(version)
}

fn profile_id(profile: FpType) -> u8 {
    match profile {
        FpType::Ecfp4 => 0,
        FpType::Ecfp6 => 1,
        FpType::Ecfp4Chiral => 2,
        FpType::Fcfp4 => 3,
        FpType::Maccs => 4,
        FpType::TopoPath => 5,
        FpType::RdkitEcfp4 => 6,
    }
}

fn profile_from_id(id: u8) -> io::Result<FpType> {
    match id {
        0 => Ok(FpType::Ecfp4),
        1 => Ok(FpType::Ecfp6),
        2 => Ok(FpType::Ecfp4Chiral),
        3 => Ok(FpType::Fcfp4),
        4 => Ok(FpType::Maccs),
        5 => Ok(FpType::TopoPath),
        6 => Ok(FpType::RdkitEcfp4),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "unknown fingerprint profile",
        )),
    }
}

fn write_hashed<W: Write>(w: &mut W, hash: &mut Sha256, bytes: &[u8]) -> io::Result<()> {
    w.write_all(bytes)?;
    hash.update(bytes);
    Ok(())
}

fn read_hashed<R: Read>(r: &mut R, hash: &mut Sha256, bytes: &mut [u8]) -> io::Result<()> {
    r.read_exact(bytes)?;
    hash.update(bytes);
    Ok(())
}

fn write_snapshot_parts<'a, W: Write>(
    mut out: W,
    profile: FpType,
    count: usize,
    fingerprints: impl Iterator<Item = &'a BitVec2048>,
) -> io::Result<()> {
    let version = env!("CARGO_PKG_VERSION").as_bytes();
    let version_len =
        u8::try_from(version.len()).map_err(|_| io::Error::other("version too long"))?;
    let count = u64::try_from(count).map_err(|_| io::Error::other("index too large"))?;
    let mut hash = Sha256::new();
    write_hashed(&mut out, &mut hash, MAGIC)?;
    write_hashed(&mut out, &mut hash, &[version_len])?;
    write_hashed(&mut out, &mut hash, version)?;
    write_hashed(&mut out, &mut hash, &[profile_id(profile)])?;
    write_hashed(&mut out, &mut hash, &count.to_le_bytes())?;
    for fp in fingerprints {
        write_hashed(&mut out, &mut hash, &fp.to_le_bytes())?;
    }
    out.write_all(&hash.finalize())
}

fn write_portable_snapshot_parts<'a, W: Write>(
    mut out: W,
    profile: FpType,
    count: usize,
    fingerprints: impl Iterator<Item = &'a BitVec2048>,
    compact: bool,
) -> io::Result<()> {
    let version = env!("CARGO_PKG_VERSION").as_bytes();
    let len = u8::try_from(version.len()).map_err(|_| io::Error::other("version too long"))?;
    let count = u64::try_from(count).map_err(|_| io::Error::other("index too large"))?;
    let mut hash = Sha256::new();
    let magic = if compact {
        COMPACT_MAGIC
    } else {
        PORTABLE_MAGIC
    };
    write_hashed(&mut out, &mut hash, magic)?;
    write_hashed(&mut out, &mut hash, &[len])?;
    write_hashed(&mut out, &mut hash, version)?;
    write_hashed(&mut out, &mut hash, &[profile_id(profile)])?;
    write_hashed(&mut out, &mut hash, &ALGORITHM_EPOCH_1_3_9.to_le_bytes())?;
    write_hashed(&mut out, &mut hash, &count.to_le_bytes())?;
    let mut row = [0u8; MAX_ROW_BYTES];
    let mut row_len = 0;
    for fp in fingerprints {
        if compact && encode_gaps(fp, &mut row, &mut row_len) {
            write_hashed(&mut out, &mut hash, &row[..row_len])?;
            continue;
        }
        let bits = fp.popcount();
        if bits <= 127 {
            // Sparse encoding stores sorted little-endian u16 bit positions.
            let mut encoded = [0u8; 256];
            encoded[0] = 1;
            encoded[1] = bits as u8;
            let mut end = 2;
            for (byte_index, &byte) in fp.to_le_bytes().iter().enumerate() {
                let mut remaining = byte;
                while remaining != 0 {
                    let bit = byte_index * 8 + remaining.trailing_zeros() as usize;
                    encoded[end..end + 2].copy_from_slice(&(bit as u16).to_le_bytes());
                    end += 2;
                    remaining &= remaining - 1;
                }
            }
            write_hashed(&mut out, &mut hash, &encoded[..end])?;
        } else {
            write_hashed(&mut out, &mut hash, &[0])?;
            write_hashed(&mut out, &mut hash, &fp.to_le_bytes())?;
        }
    }
    out.write_all(&hash.finalize())
}

fn validate_snapshot_version(
    portable: bool,
    version: &[u8],
    receipt: Option<&LegacySnapshotReceipt>,
) -> io::Result<()> {
    if receipt.is_some() && portable {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "legacy receipt requires CHFPIDX1",
        ));
    }
    if let Some(receipt) = receipt
        && (receipt.format != 1
            || receipt.algorithm_epoch != ALGORITHM_EPOCH_1_3_9
            || version != receipt.producer_version.as_bytes())
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "legacy snapshot receipt mismatch",
        ));
    }
    if !portable && receipt.is_none() && version != env!("CARGO_PKG_VERSION").as_bytes() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "fingerprint snapshot version differs: saved {:?}, running {:?}; rebuild the index with the running version",
                String::from_utf8_lossy(version),
                env!("CARGO_PKG_VERSION")
            ),
        ));
    }
    Ok(())
}

pub(crate) fn read_compatible_snapshot_header<R: Read>(
    input: &mut R,
    hash: &mut Sha256,
    max_entries: usize,
    receipt: Option<&LegacySnapshotReceipt>,
) -> io::Result<(FpType, usize, bool, bool)> {
    let mut magic = [0u8; 8];
    read_hashed(input, hash, &mut magic)?;
    if &magic != MAGIC && !is_portable_magic(&magic) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid fingerprint snapshot magic",
        ));
    }
    let portable = is_portable_magic(&magic);
    let mut n = [0u8; 1];
    read_hashed(input, hash, &mut n)?;
    let mut version = vec![0u8; n[0] as usize];
    read_hashed(input, hash, &mut version)?;
    validate_snapshot_version(portable, &version, receipt)?;
    read_hashed(input, hash, &mut n)?;
    let fp_type = profile_from_id(n[0])?;
    if portable {
        let mut epoch = [0u8; 4];
        read_hashed(input, hash, &mut epoch)?;
        if u32::from_le_bytes(epoch) != ALGORITHM_EPOCH_1_3_9 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unsupported fingerprint algorithm epoch",
            ));
        }
    }
    let mut count_bytes = [0u8; 8];
    read_hashed(input, hash, &mut count_bytes)?;
    let count = usize::try_from(u64::from_le_bytes(count_bytes)).map_err(
        crate::io_errors::data_error_from("fingerprint count is too large"),
    )?;
    if count > max_entries {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fingerprint count exceeds limit",
        ));
    }
    if let Some(receipt) = receipt
        && (receipt.profile_id != profile_id(fp_type) || receipt.entries != count as u64)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "legacy snapshot receipt mismatch",
        ));
    }
    let canonical_header =
        &magic == PORTABLE_MAGIC && version == env!("CARGO_PKG_VERSION").as_bytes();
    Ok((fp_type, count, portable, canonical_header))
}

pub(crate) fn read_snapshot_fingerprint<R: Read>(
    input: &mut R,
    hash: &mut Sha256,
    portable: bool,
) -> io::Result<BitVec2048> {
    read_snapshot_fingerprint_with_encoding(input, hash, portable).map(|(fp, _)| fp)
}

fn read_snapshot_fingerprint_with_encoding<R: Read>(
    input: &mut R,
    hash: &mut Sha256,
    portable: bool,
) -> io::Result<(BitVec2048, Option<u8>)> {
    let mut encoding = None;
    let fp = if portable {
        let mut tag = [0u8; 1];
        read_hashed(input, hash, &mut tag)?;
        encoding = Some(tag[0]);
        match tag[0] {
            0 => {
                let mut bytes = [0u8; 256];
                read_hashed(input, hash, &mut bytes)?;
                let mut words = [0u64; 32];
                for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
                    *word = u64::from_le_bytes(*chunk);
                }
                BitVec2048::from_words(words)
            }
            1 => {
                read_hashed(input, hash, &mut tag)?;
                if tag[0] > 127 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid sparse fingerprint length",
                    ));
                }
                let mut fp = BitVec2048::new();
                let mut previous = None;
                let mut positions = [0u8; 254];
                let bytes = &mut positions[..usize::from(tag[0]) * 2];
                read_hashed(input, hash, bytes)?;
                for value in bytes.as_chunks::<2>().0 {
                    let bit = usize::from(u16::from_le_bytes(*value));
                    if bit >= 2048 || previous.is_some_and(|p| bit <= p) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid sparse fingerprint position",
                        ));
                    }
                    fp.set(bit);
                    previous = Some(bit);
                }
                fp
            }
            2 => read_gap_row(input, hash)?,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unknown fingerprint encoding",
                ));
            }
        }
    } else {
        let mut bytes = [0u8; 256];
        read_hashed(input, hash, &mut bytes)?;
        let mut words = [0u64; 32];
        for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
            *word = u64::from_le_bytes(*chunk);
        }
        BitVec2048::from_words(words)
    };
    Ok((fp, encoding))
}

pub(crate) fn verify_snapshot_end<R: Read>(input: &mut R, hash: Sha256) -> io::Result<()> {
    let mut checksum = [0u8; 32];
    input.read_exact(&mut checksum)?;
    if checksum.as_slice() != hash.finalize().as_slice() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fingerprint snapshot checksum mismatch",
        ));
    }
    let mut extra = [0u8; 1];
    loop {
        match input.read(&mut extra) {
            Ok(0) => break,
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "trailing fingerprint snapshot data",
                ));
            }
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

impl PopulationSortedFingerprintIndex {
    /// Write an insertion-order snapshot without consuming this sorted index
    /// or cloning fingerprint data. Uses one `u32` per entry for a temporary
    /// inverse permutation. The caller is responsible for atomic publication.
    pub fn write_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        let mut inverse = Vec::new();
        inverse
            .try_reserve_exact(self.len())
            .map_err(|_| io::Error::other("cannot allocate inverse permutation"))?;
        inverse.resize(self.len(), 0u32);
        for (position, &original) in (0u32..).zip(&self.original_indices) {
            inverse[original as usize] = position;
        }
        write_snapshot_parts(
            out,
            self.fp_type,
            self.len(),
            inverse.into_iter().map(|i| &self.fingerprints[i as usize]),
        )
    }
    /// Write CHFPIDX2 in original insertion order without cloning fingerprints.
    pub fn write_portable_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        self.write_portable(out, false)
    }

    /// Write CHFPIDX3 in original insertion order. See
    /// [`PreparedFingerprintIndex::write_compact_snapshot`].
    pub fn write_compact_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        self.write_portable(out, true)
    }

    fn write_portable<W: Write>(&self, out: W, compact: bool) -> io::Result<()> {
        let mut inverse = Vec::new();
        inverse
            .try_reserve_exact(self.len())
            .map_err(|_| io::Error::other("cannot allocate inverse permutation"))?;
        inverse.resize(self.len(), 0u32);
        for (position, &original) in (0u32..).zip(&self.original_indices) {
            inverse[original as usize] = position;
        }
        write_portable_snapshot_parts(
            out,
            self.fp_type,
            self.len(),
            inverse.into_iter().map(|i| &self.fingerprints[i as usize]),
            compact,
        )
    }
}

impl PreparedFingerprintIndex {
    /// Write fingerprints in input order to a portable, checksummed stream.
    ///
    /// The stream records the exact crate version and fingerprint profile;
    /// loading under a different crate version is rejected. It contains no
    /// molecules or external IDs. The caller must atomically publish files and
    /// retain the corresponding input-to-ID mapping separately.
    pub fn write_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        write_snapshot_parts(
            out,
            self.fp_type,
            self.fingerprints.len(),
            self.fingerprints.iter(),
        )
    }

    /// Write the opt-in CHFPIDX2 encoding with a fingerprint algorithm epoch.
    ///
    /// Unlike CHFPIDX1, compatibility is tied to the fingerprint algorithm
    /// epoch and profile, rather than the producing crate version. The producer
    /// version remains in the header for provenance. Streaming scans support
    /// the same compatibility and fingerprint decoding rules.
    pub fn write_portable_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        write_portable_snapshot_parts(
            out,
            self.fp_type,
            self.len(),
            self.fingerprints.iter(),
            false,
        )
    }

    /// Write the opt-in CHFPIDX3 encoding, which is smaller than CHFPIDX2.
    ///
    /// It has the same header, checksum and compatibility rules, and stores
    /// the set bits of a sparse fingerprint as one-byte gaps instead of
    /// two-byte positions. Versions of this crate that only know CHFPIDX2
    /// reject it.
    pub fn write_compact_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        write_portable_snapshot_parts(
            out,
            self.fp_type,
            self.len(),
            self.fingerprints.iter(),
            true,
        )
    }

    /// Write a half-open range as an independent CHFPIDX2 segment without
    /// cloning fingerprints. Segment-local IDs start at zero; a caller must
    /// retain segment order to reconstruct original IDs. Invalid ranges fail
    /// before writing, while an I/O failure may leave partial output.
    pub fn write_portable_snapshot_range<W: Write>(
        &self,
        range: std::ops::Range<usize>,
        out: W,
    ) -> io::Result<()> {
        let slice = self.fingerprints.get(range).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "fingerprint range outside index",
            )
        })?;
        write_portable_snapshot_parts(out, self.fp_type, slice.len(), slice.iter(), false)
    }

    /// Write a snapshot to a temporary file in the destination directory and
    /// atomically replace the destination once writing and file sync succeed.
    /// The parent directory is not synced; callers needing crash durability
    /// across a power loss must sync it using an appropriate platform API.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn save_snapshot_atomic(&self, path: &std::path::Path) -> io::Result<()> {
        use std::io::BufWriter;
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(std::path::Path::new("."));
        let mut tmp = tempfile::NamedTempFile::new_in(parent)?;
        {
            let mut writer = BufWriter::new(tmp.as_file_mut());
            self.write_snapshot(&mut writer)?;
            writer.flush()?;
        }
        tmp.as_file().sync_all()?;
        tmp.persist(path).map_err(|e| e.error)?;
        Ok(())
    }

    /// Read and verify a snapshot file under the caller's entry limit.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn load_snapshot_file(path: &std::path::Path, max_entries: usize) -> io::Result<Self> {
        use std::io::{Seek, SeekFrom};
        let mut file = std::fs::File::open(path)?;
        let metadata = file.metadata()?;
        // Reject impossible declared counts before reserving memory. The
        // shortest header has an empty version; actual snapshots are longer.
        // Non-regular files retain stream semantics and the caller's limit.
        let limit = if metadata.is_file() {
            const MIN_OVERHEAD: u64 = 8 + 1 + 1 + 8 + 32;
            let mut magic = [0u8; 8];
            file.read_exact(&mut magic)?;
            file.seek(SeekFrom::Start(0))?;
            let minimum_entry_bytes = if is_portable_magic(&magic) { 2 } else { 256 };
            let possible = metadata.len().saturating_sub(MIN_OVERHEAD) / minimum_entry_bytes;
            max_entries.min(usize::try_from(possible).unwrap_or(usize::MAX))
        } else {
            max_entries
        };
        Self::read_snapshot(std::io::BufReader::new(file), limit)
    }

    /// Read and verify a snapshot, limiting its number of entries before allocation.
    ///
    /// This consumes a finite stream to EOF, rejects trailing data and validates
    /// the checksum. Derived popcounts are reconstructed from stored bits.
    pub fn read_snapshot<R: Read>(input: R, max_entries: usize) -> io::Result<Self> {
        Self::read_snapshot_inner(input, max_entries, None)
    }

    /// Read a CHFPIDX1 snapshot using a receipt stored in trusted storage.
    /// The receipt must come from `certify_legacy_snapshot_against` and remain
    /// bound to this exact file and algorithm epoch. Its checksum is not a
    /// signature. An untrusted receipt can cause incompatible bits to be used.
    pub fn read_legacy_snapshot_with_receipt<R: Read>(
        input: R,
        max_entries: usize,
        receipt: &LegacySnapshotReceipt,
    ) -> io::Result<Self> {
        Self::read_snapshot_inner(input, max_entries, Some(receipt))
    }

    fn read_snapshot_inner<R: Read>(
        input: R,
        max_entries: usize,
        receipt: Option<&LegacySnapshotReceipt>,
    ) -> io::Result<Self> {
        Self::read_snapshot_inner_with_canonical(input, max_entries, receipt)
            .map(|(index, _)| index)
    }

    /// Read and verify a snapshot while identifying byte-for-byte canonical
    /// CHFPIDX2 encoding for this producer. This is an internal optimization;
    /// compatible but noncanonical streams remain accepted.
    pub(crate) fn read_snapshot_with_canonical<R: Read>(
        input: R,
        max_entries: usize,
    ) -> io::Result<(Self, bool)> {
        Self::read_snapshot_inner_with_canonical(input, max_entries, None)
    }

    fn read_snapshot_inner_with_canonical<R: Read>(
        mut input: R,
        max_entries: usize,
        receipt: Option<&LegacySnapshotReceipt>,
    ) -> io::Result<(Self, bool)> {
        let mut hash = Sha256::new();
        let (fp_type, count, portable, mut canonical) =
            read_compatible_snapshot_header(&mut input, &mut hash, max_entries, receipt)?;
        let mut fingerprints = Vec::new();
        let mut popcounts = Vec::new();
        for _ in 0..count {
            let (fp, encoding) =
                read_snapshot_fingerprint_with_encoding(&mut input, &mut hash, portable)?;
            // Reserve only after the corresponding input arrives, so a short
            // stream cannot cause an allocation based solely on its header.
            if fingerprints.len() == fingerprints.capacity() {
                let chunk = (count - fingerprints.len()).min(1024);
                fingerprints
                    .try_reserve(chunk)
                    .map_err(|_| io::Error::other("cannot allocate fingerprint index"))?;
            }
            if popcounts.len() == popcounts.capacity() {
                let chunk = (count - popcounts.len()).min(1024);
                popcounts
                    .try_reserve(chunk)
                    .map_err(|_| io::Error::other("cannot allocate popcounts"))?;
            }
            let count = fp.popcount();
            canonical &= encoding == Some(if count <= 127 { 1 } else { 0 });
            popcounts.push(count);
            fingerprints.push(fp);
        }
        if let Some(receipt) = receipt
            && hash.clone().finalize().as_slice() != receipt.content_sha256
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "legacy snapshot receipt checksum mismatch",
            ));
        }
        verify_snapshot_end(&mut input, hash)?;
        Ok((
            Self {
                fp_type,
                fingerprints,
                popcount_buckets: super::build_popcount_buckets(&popcounts),
                popcounts,
            },
            canonical,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits_index(rows: &[Vec<usize>]) -> PreparedFingerprintIndex {
        let mut index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        for row in rows {
            let mut fp = BitVec2048::new();
            for &bit in row {
                fp.set(bit);
            }
            index.push_fingerprint(fp);
        }
        index
    }

    fn compact_bytes(index: &PreparedFingerprintIndex) -> Vec<u8> {
        let mut bytes = Vec::new();
        index.write_compact_snapshot(&mut bytes).unwrap();
        bytes
    }

    #[test]
    fn compact_snapshot_round_trips_every_row_shape() {
        let rows = vec![
            vec![],
            vec![0],
            vec![2047],
            // Gaps of exactly 254, 255, 256 and 511 clear bits.
            vec![0, 255, 511, 768, 1280],
            (0..255).collect(),
            (0..256).collect(),
            (0..2048).collect(),
            (0..200).map(|i| i * 10).collect(),
        ];
        let index = bits_index(&rows);
        let bytes = compact_bytes(&index);
        assert_eq!(&bytes[..8], b"CHFPIDX3");
        let header = inspect_snapshot_header(bytes.as_slice()).unwrap();
        assert_eq!(header.format_version, 3);
        assert!(header.version_compatible);
        let read = PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), rows.len()).unwrap();
        assert_eq!(read.fingerprints, index.fingerprints);
        assert_eq!(read.popcounts, index.popcounts);

        let mut portable = Vec::new();
        index.write_portable_snapshot(&mut portable).unwrap();
        assert!(bytes.len() < portable.len());

        // The sorted index writes the same bytes, in insertion order.
        let mut sorted = Vec::new();
        index
            .clone()
            .into_population_sorted()
            .write_compact_snapshot(&mut sorted)
            .unwrap();
        assert_eq!(sorted, bytes);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn compact_snapshot_is_readable_by_scan_and_random_access() {
        use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot};
        use crate::verified_snapshot::VerifiedSnapshot;

        let index = bits_index(&[vec![1, 900], vec![2047], vec![1, 900, 901]]);
        let bytes = compact_bytes(&index);
        let query = index.fingerprints[0].clone();
        let options = SnapshotScanOptions {
            threshold: 0.5,
            k: 3,
            max_entries: 3,
            max_results: 3,
        };
        let expected = index.search_fp_threshold(&query, 0.5, 3);
        let scanned = scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, options).unwrap();
        assert_eq!(scanned.hits, expected);
        let mut random = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 3).unwrap();
        let (report, _) = random.search(&query, options).unwrap();
        assert_eq!(report.hits, expected);
    }

    #[test]
    fn compact_snapshot_rejects_damaged_input() {
        let index = bits_index(&[vec![1, 900], vec![2047]]);
        let bytes = compact_bytes(&index);
        for len in 0..bytes.len() {
            assert!(PreparedFingerprintIndex::read_snapshot(&bytes[..len], 2).is_err());
        }
        for position in 0..bytes.len() {
            let mut damaged = bytes.clone();
            damaged[position] ^= 0x40;
            assert!(PreparedFingerprintIndex::read_snapshot(damaged.as_slice(), 2).is_err());
        }
        // A gap that runs past the last bit is refused before the checksum.
        let mut row = &[9u8, 255, 255, 255, 255, 255, 255, 255, 255, 255][..];
        let error = read_gap_row(&mut row, &mut Sha256::new()).unwrap_err();
        assert!(error.to_string().contains("gap fingerprint"));
    }

    #[test]
    fn legacy_certification_checks_input_and_receipt_metadata() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let index =
            PreparedFingerprintIndex::try_new(std::slice::from_ref(&mol), FpType::Ecfp4).unwrap();
        let other_profile = PreparedFingerprintIndex::try_new(&[mol], FpType::Maccs).unwrap();
        let other = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        let receipt = certify_legacy_snapshot_against(bytes.as_slice(), &index, 1).unwrap();
        assert_eq!(receipt.entries, 1);
        assert!(
            PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
                bytes.as_slice(),
                1,
                &receipt
            )
            .is_ok()
        );
        assert!(certify_legacy_snapshot_against(bytes.as_slice(), &other, 1).is_err());
        let error =
            certify_legacy_snapshot_against(bytes.as_slice(), &other_profile, 1).unwrap_err();
        assert!(error.to_string().contains("profile differs"));
        assert!(inspect_snapshot_header(b"BADMAGIC".as_slice()).is_err());
        assert!(certify_legacy_snapshot_against(bytes.as_slice(), &index, 0).is_err());
        let mut corrupt = bytes.clone();
        corrupt[0] ^= 1;
        assert!(certify_legacy_snapshot_against(corrupt.as_slice(), &index, 1).is_err());
        let mut corrupt = bytes.clone();
        corrupt[9] = 0xff;
        assert!(certify_legacy_snapshot_against(corrupt.as_slice(), &index, 1).is_err());
        let mut corrupt = bytes.clone();
        let fingerprint_offset = 9 + bytes[8] as usize + 1 + 8;
        corrupt[fingerprint_offset] ^= 1;
        assert!(certify_legacy_snapshot_against(corrupt.as_slice(), &index, 1).is_err());
        let mut corrupt = bytes.clone();
        *corrupt.last_mut().unwrap() ^= 1;
        assert!(certify_legacy_snapshot_against(corrupt.as_slice(), &index, 1).is_err());
        let mut corrupt = bytes.clone();
        corrupt.push(0);
        assert!(certify_legacy_snapshot_against(corrupt.as_slice(), &index, 1).is_err());
        let mut wrong_receipt = receipt.clone();
        wrong_receipt.entries = 0;
        assert!(
            PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
                bytes.as_slice(),
                1,
                &wrong_receipt
            )
            .is_err()
        );
        let mut wrong_receipt = receipt;
        wrong_receipt.producer_version.push('x');
        assert!(
            PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
                bytes.as_slice(),
                1,
                &wrong_receipt
            )
            .is_err()
        );
    }

    #[test]
    fn snapshot_accepts_an_interrupted_eof_read() {
        struct InterruptedEof {
            cursor: std::io::Cursor<Vec<u8>>,
            interrupted: bool,
        }
        impl Read for InterruptedEof {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.cursor.position() as usize == self.cursor.get_ref().len()
                    && !self.interrupted
                {
                    self.interrupted = true;
                    return Err(io::Error::from(io::ErrorKind::Interrupted));
                }
                self.cursor.read(buf)
            }
        }
        let index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        let input = InterruptedEof {
            cursor: std::io::Cursor::new(bytes),
            interrupted: false,
        };
        assert!(
            PreparedFingerprintIndex::read_snapshot(input, 0)
                .unwrap()
                .is_empty()
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn truncated_file_cannot_request_an_impossible_allocation() {
        let index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        let count_offset = 9 + bytes[8] as usize + 1;
        bytes[count_offset..count_offset + 8].copy_from_slice(&1_000_000u64.to_le_bytes());
        let mut file = tempfile::NamedTempFile::new().unwrap();
        file.write_all(&bytes).unwrap();
        let error =
            PreparedFingerprintIndex::load_snapshot_file(file.path(), usize::MAX).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("count exceeds limit"));
    }

    #[test]
    fn truncated_stream_with_large_claim_fails_on_missing_fingerprint() {
        let index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        let count_offset = 9 + bytes[8] as usize + 1;
        bytes[count_offset..count_offset + 8].copy_from_slice(&1_000_000u64.to_le_bytes());
        let error =
            PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), usize::MAX).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
    }
    #[test]
    fn snapshots_preserve_exact_search_and_refuse_corruption() {
        let db: Vec<_> = ["CCO", "C", "c1ccccc1", "CCN"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        for profile in [
            FpType::Ecfp4,
            FpType::Ecfp6,
            FpType::Ecfp4Chiral,
            FpType::Fcfp4,
            FpType::Maccs,
            FpType::TopoPath,
            FpType::RdkitEcfp4,
        ] {
            let index = PreparedFingerprintIndex::try_new(&db, profile).unwrap();
            let mut bytes = Vec::new();
            index.write_snapshot(&mut bytes).unwrap();
            let restored =
                PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), db.len()).unwrap();
            assert_eq!(restored.fp_type(), profile);
            for q in &db {
                for threshold in [0.0, 0.7, 0.9, 1.0] {
                    assert_eq!(
                        index.try_search_threshold(q, threshold, db.len()).unwrap(),
                        restored
                            .try_search_threshold(q, threshold, db.len())
                            .unwrap()
                    );
                }
            }
            assert!(
                PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), db.len() - 1).is_err()
            );
            let mut corrupt = bytes.clone();
            let pos = corrupt.len() - 33;
            corrupt[pos] ^= 1;
            assert!(PreparedFingerprintIndex::read_snapshot(corrupt.as_slice(), db.len()).is_err());
            assert!(
                PreparedFingerprintIndex::read_snapshot(&bytes[..bytes.len() - 1], db.len())
                    .is_err()
            );
            bytes.push(0);
            assert!(PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), db.len()).is_err());
        }
    }
    #[test]
    fn empty_snapshot_and_header_validation() {
        let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut data = Vec::new();
        empty.write_snapshot(&mut data).unwrap();
        assert!(
            PreparedFingerprintIndex::read_snapshot(data.as_slice(), 0)
                .unwrap()
                .is_empty()
        );
        let mut bad_magic = data.clone();
        bad_magic[0] ^= 1;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_magic.as_slice(), 0).is_err());
        let mut bad_version = data.clone();
        bad_version[9] ^= 1;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_version.as_slice(), 0).is_err());
        let mut bad_profile = data.clone();
        let profile_offset = 9 + data[8] as usize;
        bad_profile[profile_offset] = u8::MAX;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_profile.as_slice(), 0).is_err());
    }
    #[test]
    fn sorted_snapshot_matches_prepared_bytes_without_consuming_index() {
        let db: Vec<_> = ["CCO", "C", "c1ccccc1", "CCN", "C"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let original = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
        let sorted = original.clone().into_population_sorted();
        let mut expected = Vec::new();
        let mut actual = Vec::new();
        original.write_snapshot(&mut expected).unwrap();
        sorted.write_snapshot(&mut actual).unwrap();
        assert_eq!(actual, expected);
        let loaded = PreparedFingerprintIndex::read_snapshot(actual.as_slice(), db.len()).unwrap();
        for q in &db {
            assert_eq!(
                loaded.try_search_threshold(q, 0.7, db.len()).unwrap(),
                sorted.try_search_threshold(q, 0.7, db.len()).unwrap()
            );
        }
        let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4).into_population_sorted();
        let mut bytes = Vec::new();
        empty.write_snapshot(&mut bytes).unwrap();
        assert!(
            PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), 0)
                .unwrap()
                .is_empty()
        );
    }
    #[test]
    fn sorted_index_restores_insertion_order_for_snapshot() {
        let db: Vec<_> = ["CCO", "C", "c1ccccc1", "CCN", "C", "CCO"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let original = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
        let sorted = original.clone().into_population_sorted();
        let restored = sorted.into_prepared();
        let mut data = Vec::new();
        restored.write_snapshot(&mut data).unwrap();
        let loaded = PreparedFingerprintIndex::read_snapshot(data.as_slice(), db.len()).unwrap();
        for q in &db {
            for threshold in [0.0, 0.7, 0.9, 1.0] {
                let expected = original
                    .try_search_threshold(q, threshold, db.len())
                    .unwrap();
                assert_eq!(
                    loaded.try_search_threshold(q, threshold, db.len()).unwrap(),
                    expected
                );
                assert_eq!(
                    loaded
                        .clone()
                        .into_population_sorted()
                        .try_search_threshold(q, threshold, db.len())
                        .unwrap(),
                    expected
                );
            }
        }
        let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4)
            .into_population_sorted()
            .into_prepared();
        assert!(empty.is_empty());
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn atomic_file_snapshot_replaces_and_loads() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("index.bin");
        std::fs::write(&path, b"old data").unwrap();
        let mol = chematic_smiles::parse("CCO").unwrap();
        let index =
            PreparedFingerprintIndex::try_new(std::slice::from_ref(&mol), FpType::RdkitEcfp4)
                .unwrap();
        index.save_snapshot_atomic(&path).unwrap();
        let loaded = PreparedFingerprintIndex::load_snapshot_file(&path, 1).unwrap();
        assert_eq!(
            loaded.try_search_threshold(&mol, 0.9, 1).unwrap(),
            index.try_search_threshold(&mol, 0.9, 1).unwrap()
        );
        assert!(PreparedFingerprintIndex::load_snapshot_file(&path, 0).is_err());
        let original = std::fs::read(&path).unwrap();
        assert!(
            index
                .save_snapshot_atomic(&dir.path().join("missing").join("index"))
                .is_err()
        );
        assert_eq!(std::fs::read(&path).unwrap(), original);
    }
    #[test]
    fn portable_sparse_and_dense_encodings_round_trip_and_validate() {
        let mut index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        for bits in [0usize, 1, 127, 128, 2048] {
            let mut fp = BitVec2048::new();
            for bit in 0..bits {
                fp.set(bit);
            }
            index.push_fingerprint(fp);
        }
        let mut bytes = Vec::new();
        index.write_portable_snapshot(&mut bytes).unwrap();
        let restored = PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), 5).unwrap();
        assert_eq!(restored.fingerprints, index.fingerprints);
        for query in &index.fingerprints {
            for threshold in [0.0, 0.5, 0.9, 1.0] {
                let report = crate::snapshot_scan::scan_snapshot(
                    bytes.as_slice(),
                    FpType::Ecfp4,
                    query,
                    crate::snapshot_scan::SnapshotScanOptions {
                        threshold,
                        k: 5,
                        max_entries: 5,
                        max_results: 5,
                    },
                )
                .unwrap();
                assert_eq!(report.hits, index.search_fp_threshold(query, threshold, 5));
            }
        }
        // Two bytes for the empty fingerprint, four for one bit, 256 for
        // 127 bits, and 257 bytes for each dense fingerprint.
        let header_len = 8 + 1 + env!("CARGO_PKG_VERSION").len() + 1 + 4 + 8;
        assert_eq!(bytes.len(), header_len + 2 + 4 + 256 + 257 + 257 + 32);
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), &bytes).unwrap();
        assert_eq!(
            PreparedFingerprintIndex::load_snapshot_file(file.path(), 5)
                .unwrap()
                .fingerprints,
            index.fingerprints
        );
        assert!(PreparedFingerprintIndex::load_snapshot_file(file.path(), 4).is_err());
        let mut bad_tag = bytes.clone();
        bad_tag[header_len] = 2;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_tag.as_slice(), 5).is_err());
        let mut bad_count = bytes.clone();
        bad_count[header_len + 1] = 128;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_count.as_slice(), 5).is_err());
        let mut bad_position = bytes.clone();
        // Second entry has one bit; its position must be below 2048.
        bad_position[header_len + 4] = 0xff;
        bad_position[header_len + 5] = 0xff;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_position.as_slice(), 5).is_err());
        let mut bad_order = bytes.clone();
        let third = header_len + 2 + 4;
        bad_order[third + 4] = 0;
        bad_order[third + 5] = 0;
        assert!(PreparedFingerprintIndex::read_snapshot(bad_order.as_slice(), 5).is_err());
        for end in 0..bytes.len() {
            assert!(PreparedFingerprintIndex::read_snapshot(&bytes[..end], 5).is_err());
        }
    }

    #[test]
    fn sparse_positions_are_read_in_one_bounded_chunk_and_allow_short_reads() {
        struct CountingReader<'a> {
            bytes: &'a [u8],
            calls: usize,
            maximum: usize,
        }
        impl Read for CountingReader<'_> {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                self.calls += 1;
                let length = out.len().min(self.bytes.len()).min(self.maximum);
                out[..length].copy_from_slice(&self.bytes[..length]);
                self.bytes = &self.bytes[length..];
                Ok(length)
            }
        }
        let mut index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut fp = BitVec2048::new();
        for bit in 0..127 {
            fp.set(bit * 11);
        }
        index.push_fingerprint(fp);
        let mut snapshot = Vec::new();
        index.write_portable_snapshot(&mut snapshot).unwrap();
        let mut reader = CountingReader {
            bytes: &snapshot,
            calls: 0,
            maximum: usize::MAX,
        };
        let actual = PreparedFingerprintIndex::read_snapshot(&mut reader, 1).unwrap();
        assert_eq!(actual.fingerprints, index.fingerprints);
        assert!(reader.calls < 20, "{} read calls", reader.calls);
        let mut short = CountingReader {
            bytes: &snapshot,
            calls: 0,
            maximum: 3,
        };
        let actual = PreparedFingerprintIndex::read_snapshot(&mut short, 1).unwrap();
        assert_eq!(actual.fingerprints, index.fingerprints);
    }
    #[test]
    fn portable_sorted_snapshot_matches_original_bytes() {
        let molecules: Vec<_> = ["CCO", "C", "CCN", "c1ccccc1", "CCO"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let index = PreparedFingerprintIndex::try_new(&molecules, FpType::RdkitEcfp4).unwrap();
        let sorted = index.clone().into_population_sorted();
        let mut a = Vec::new();
        let mut b = Vec::new();
        index.write_portable_snapshot(&mut a).unwrap();
        sorted.write_portable_snapshot(&mut b).unwrap();
        assert_eq!(a, b);
        let restored =
            PreparedFingerprintIndex::read_snapshot(b.as_slice(), molecules.len()).unwrap();
        assert_eq!(
            index.search_fp_threshold(&index.fingerprints[0], 0.7, 10),
            restored.search_fp_threshold(&index.fingerprints[0], 0.7, 10)
        );
    }
}
