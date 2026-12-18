//! Deferred SMILES metadata. File data is verified again before first use.
use super::{CompactStrings, dedup_smiles::DecodedDictionary};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use sha2::{Digest, Sha256};
use std::io::{Read, Seek, SeekFrom};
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

    pub(super) fn get(&self, index: usize) -> PyResult<Option<&str>> {
        match self {
            Self::Ready(rows) => Ok(rows.get(index)),
            Self::Lazy { .. } => Ok(match self.verified()? {
                VerifiedSmiles::Plain(rows) => rows.get(index),
                VerifiedSmiles::Dictionary(rows) => rows.get(index),
            }),
        }
    }

    /// Saving the index needs all rows, so expand a dictionary only then.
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
