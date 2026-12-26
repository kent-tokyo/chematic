//! An SDF reader that parses records ahead on several threads and returns them
//! in file order. Items are those of [`chematic_mol::SdfFileReader`].

use std::collections::VecDeque;
use std::fs::File;
use std::io::BufReader;

use chematic_mol::{MolParseError, SdfFileReader, SdfRawRecord, SdfRecord};
use pyo3::Python;

use super::reader_pool::Ahead;

/// The first batch is one record, so that reading a file's first molecule costs
/// no more than before; later batches double up to these limits.
const MAX_BATCH_RECORDS: usize = 256;
const MAX_BATCH_BYTES: usize = 4 << 20;

type Raw = Result<SdfRawRecord, MolParseError>;
type Parsed = Result<SdfRecord, MolParseError>;

fn parse(record: &Raw) -> Parsed {
    record.as_ref().map_err(Clone::clone)?.parse()
}

pub(super) struct SdfReadAhead {
    reader: SdfFileReader<BufReader<File>>,
    batch: usize,
    ready: VecDeque<Parsed>,
    /// The batch being parsed while `ready` is handed out.
    ahead: Option<Ahead<Raw, Parsed>>,
}

impl SdfReadAhead {
    pub(super) fn new(reader: SdfFileReader<BufReader<File>>) -> Self {
        Self {
            reader,
            batch: 1,
            ready: VecDeque::new(),
            ahead: None,
        }
    }

    pub(super) fn next(&mut self, py: Python<'_>) -> Option<Parsed> {
        if self.ready.is_empty() {
            py.detach(|| self.fill());
        }
        self.ready.pop_front()
    }

    fn fill(&mut self) {
        let first = self.batch == 1;
        let Some(ahead) = self.ahead.take() else {
            self.ready =
                super::reader_pool::map_in_order(self.frame(), |record| parse(&record)).into();
            if !first {
                let next = self.frame();
                self.read_ahead(next);
            }
            return;
        };
        // Frame the next batch while the workers finish this one.
        let next = self.frame();
        self.ready = ahead.take().into();
        self.read_ahead(next);
    }

    fn read_ahead(&mut self, raw: Vec<Raw>) {
        if !raw.is_empty() {
            self.ahead = Some(Ahead::start(raw, parse));
        }
    }

    fn frame(&mut self) -> Vec<Raw> {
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
        raw
    }
}
