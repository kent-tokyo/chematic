//! Deferred SMILES metadata. File data is verified again before first use.
use super::{CompactStrings, dedup_smiles::DecodedDictionary};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use sha2::{Digest, Sha256};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::sync::{Mutex, OnceLock};

pub(super) enum VerifiedSmiles {
    Plain(CompactStrings),
    Dictionary(DecodedDictionary),
}

pub(super) enum SmilesStorage {
    Ready(CompactStrings),
    Lazy {
        file: Mutex<std::fs::File>,
        offset: u64,
        size: usize,
        count: usize,
        deduplicated: bool,
        expanded_limit: usize,
        digest: [u8; 32],
        cached: OnceLock<Result<VerifiedSmiles, String>>,
        expanded: OnceLock<Result<CompactStrings, String>>,
    },
}

impl SmilesStorage {
    fn verified(&self) -> PyResult<&VerifiedSmiles> {
        let Self::Lazy {
            file,
            offset,
            size,
            count,
            deduplicated,
            expanded_limit,
            digest,
            cached,
            ..
        } = self
        else {
            unreachable!("only lazy storage needs verification");
        };
        cached
            .get_or_init(|| {
                let mut file = file
                    .lock()
                    .map_err(|_| "SMILES file lock poisoned".to_string())?;
                file.seek(SeekFrom::Start(*offset))
                    .map_err(|e| e.to_string())?;
                let mut data = Vec::new();
                data.try_reserve_exact(*size)
                    .map_err(|_| "cannot allocate SMILES metadata".to_string())?;
                data.resize(*size, 0);
                file.read_exact(&mut data).map_err(|e| e.to_string())?;
                if Sha256::digest(&data).as_slice() != digest {
                    return Err("SMILES metadata checksum mismatch".to_string());
                }
                if *deduplicated {
                    Ok(VerifiedSmiles::Dictionary(super::dedup_smiles::decode(
                        &data,
                        *count,
                        *expanded_limit,
                    )?))
                } else {
                    let rows: CompactStrings =
                        serde_json::from_slice(&data).map_err(|e| e.to_string())?;
                    if rows.len() != *count {
                        return Err("SMILES count differs from index".to_string());
                    }
                    Ok(VerifiedSmiles::Plain(rows))
                }
            })
            .as_ref()
            .map_err(|e| PyValueError::new_err(e.clone()))
    }

    /// Return the verified encoded dictionary metadata without expanding rows.
    /// Preserve the existing save limit on the total expanded text size.
    pub(super) fn reusable_dictionary(&self, limit: usize) -> PyResult<Option<(usize, [u8; 32])>> {
        let Self::Lazy {
            size,
            deduplicated: true,
            digest,
            ..
        } = self
        else {
            return Ok(None);
        };
        let VerifiedSmiles::Dictionary(dictionary) = self.verified()? else {
            return Err(PyValueError::new_err("invalid SMILES dictionary state"));
        };
        if dictionary.expanded_bytes() > limit {
            return Err(PyValueError::new_err(
                "expanded SMILES exceed max_metadata_bytes",
            ));
        }
        if !dictionary.is_canonical().map_err(PyValueError::new_err)? {
            return Ok(None);
        }
        Ok(Some((*size, *digest)))
    }

    /// Copy the original encoded bytes. The caller must hash the actual bytes
    /// copied against the verified digest before publishing the destination.
    pub(super) fn copy_encoded(&self, out: &mut impl Write) -> io::Result<()> {
        let Self::Lazy {
            file,
            offset,
            size,
            deduplicated: true,
            ..
        } = self
        else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "no encoded dictionary",
            ));
        };
        let mut file = file
            .lock()
            .map_err(|_| io::Error::other("SMILES file lock poisoned"))?;
        file.seek(SeekFrom::Start(*offset))?;
        let size = u64::try_from(*size).map_err(|_| io::Error::other("SMILES size overflows"))?;
        let expected_end = offset
            .checked_add(size)
            .ok_or_else(|| io::Error::other("SMILES size overflows"))?;
        if file.metadata()?.len() != expected_end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SMILES source length changed",
            ));
        }
        let copied = io::copy(&mut (&mut *file).take(size), out)?;
        if copied != size || file.metadata()?.len() != expected_end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SMILES source length changed",
            ));
        }
        Ok(())
    }

    /// Verify and cache lazy metadata without expanding a deduplicated dictionary.
    pub(super) fn verify(&self) -> PyResult<()> {
        match self {
            Self::Ready(_) => Ok(()),
            Self::Lazy { .. } => self.verified().map(|_| ()),
        }
    }

    pub(super) fn get(&self, index: usize) -> PyResult<Option<&str>> {
        match self {
            Self::Ready(rows) => Ok(rows.get(index)),
            Self::Lazy { .. } => Ok(match self.verified()? {
                VerifiedSmiles::Plain(rows) => rows.get(index),
                VerifiedSmiles::Dictionary(rows) => rows.get(index),
            }),
        }
    }

    /// Expand a dictionary only for callers that need the complete row sequence.
    pub(super) fn rows(&self) -> PyResult<&CompactStrings> {
        match self {
            Self::Ready(rows) => Ok(rows),
            Self::Lazy { expanded, .. } => match self.verified()? {
                VerifiedSmiles::Plain(rows) => Ok(rows),
                VerifiedSmiles::Dictionary(rows) => expanded
                    .get_or_init(|| rows.expand())
                    .as_ref()
                    .map_err(|e| PyValueError::new_err(e.clone())),
            },
        }
    }
}
