//! Deferred SMILES metadata. File data is verified again before first use.
use super::CompactStrings;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use sha2::{Digest, Sha256};
use std::io::{Read, Seek, SeekFrom};
use std::sync::{Mutex, OnceLock};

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
        cached: OnceLock<Result<CompactStrings, String>>,
    },
}

impl SmilesStorage {
    pub(super) fn rows(&self) -> PyResult<&CompactStrings> {
        match self {
            Self::Ready(rows) => Ok(rows),
            Self::Lazy {
                file,
                offset,
                size,
                count,
                deduplicated,
                expanded_limit,
                digest,
                cached,
            } => {
                let result = cached.get_or_init(|| {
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
                    let rows: CompactStrings = if *deduplicated {
                        super::dedup_smiles::decode(&data, *count, *expanded_limit)?
                    } else {
                        serde_json::from_slice(&data).map_err(|e| e.to_string())?
                    };
                    if rows.len() != *count {
                        return Err("SMILES count differs from index".to_string());
                    }
                    Ok(rows)
                });
                result
                    .as_ref()
                    .map_err(|e| PyValueError::new_err(e.clone()))
            }
        }
    }
}
