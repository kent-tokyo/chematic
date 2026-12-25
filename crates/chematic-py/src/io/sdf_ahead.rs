//! An SDF reader that parses a batch of records ahead on several threads and
//! returns them in file order. Items are those of
//! [`chematic_mol::SdfFileReader`].

use std::collections::VecDeque;
use std::fs::File;
use std::io::BufReader;

use chematic_mol::{MolParseError, SdfFileReader, SdfRecord};
use pyo3::Python;

/// The first batch is one record, so that reading a file's first molecule costs
/// no more than before; later batches double up to these limits.
const MAX_BATCH_RECORDS: usize = 256;
const MAX_BATCH_BYTES: usize = 4 << 20;

pub(super) struct SdfReadAhead {
    reader: SdfFileReader<BufReader<File>>,
    batch: usize,
    ready: VecDeque<Result<SdfRecord, MolParseError>>,
}

impl SdfReadAhead {
    pub(super) fn new(reader: SdfFileReader<BufReader<File>>) -> Self {
        Self {
            reader,
            batch: 1,
            ready: VecDeque::new(),
        }
    }

    pub(super) fn next(&mut self, py: Python<'_>) -> Option<Result<SdfRecord, MolParseError>> {
        if self.ready.is_empty() {
            py.detach(|| self.fill());
        }
        self.ready.pop_front()
    }

    fn fill(&mut self) {
        let mut raw = Vec::with_capacity(self.batch);
        let mut bytes = 0;
        while raw.len() < self.batch && bytes < MAX_BATCH_BYTES {
            let Some(record) = self.reader.next_raw() else {
                break;
            };
            bytes += record.as_ref().map_or(0, |r| r.len_bytes());
            raw.push(record);
        }
        self.batch = (self.batch * 4).min(MAX_BATCH_RECORDS);
        self.ready = super::reader_pool::map_in_order(raw, |record| {
            record.and_then(|record| record.parse())
        })
        .into();
    }
}
