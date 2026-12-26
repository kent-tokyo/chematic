//! Run random SDF-like inputs through `SdfValidator` and the molecule readers
//! and print what they did,
//! one line per case, for `sdf-check` (see ../lean/Main.lean).
//! Usage: `sdf-diff-harness SEED CASES`.

use std::io::{BufReader, Write};
use std::path::Path;

use chematic_mol::sdf_validate::{
    SdfCheckpoint, SdfValidateOptions, SdfValidator, ValidatedSdfRecord,
};

use chematic_mol::{SdfDataset, SdfFileReader, SdfReader, SdfRecordReader};
use std::io::BufRead;

/// Lines without their newline, with the kind the model gives them.
const LINES: [(char, &str); 12] = [
    ('T', "$$$$"),
    ('T', "$$$$\r"),
    ('B', ""),
    ('B', "  "),
    ('B', "\t\r"),
    ('O', "$$$$ "),
    ('O', " $$$$"),
    ('O', "$$$$$"),
    ('O', "name"),
    ('O', "M  END"),
    ('O', "  0  0  0  0  0  0  0  0  0  0999 V2000"),
    ('O', "> <field>"),
];

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
}

fn options(max_record_bytes: usize) -> SdfValidateOptions {
    SdfValidateOptions {
        chemistry: false,
        max_record_bytes,
        keep_records: false,
    }
}

/// One record as the model reports it; `bytes` must be that part of `input`.
fn describe(record: &ValidatedSdfRecord, input: &[u8]) -> String {
    let start = record.byte_offset as usize;
    let source = input.get(start..start + record.raw.len());
    let bytes = if source == Some(record.raw.as_slice()) {
        record.raw.len().to_string()
    } else {
        "not-the-source".into()
    };
    // `first_line` is the record's name line, which is its first line.
    format!("{}:{start}:{}:{bytes}", record.index, record.first_line)
}

/// What the molecule readers make of `input`: the text sizes `SdfFileReader`
/// frames (from a slice, then line by line), the ranges `SdfDataset` indexes,
/// and how many records `SdfRecordReader` and `SdfReader` read.
fn readers(input: &[u8], path: &Path) -> String {
    let join = |v: Vec<String>| v.join(",");
    let sizes = |mut reader: SdfFileReader<Box<dyn BufRead + '_>>| {
        let mut sizes = Vec::new();
        while let Some(record) = reader.next_raw() {
            sizes.push(record.expect("within limits").len_bytes().to_string());
        }
        sizes
    };
    let framed = sizes(SdfFileReader::new(Box::new(input)));
    let by_line = sizes(SdfFileReader::new(Box::new(BufReader::with_capacity(
        3, input,
    ))));
    std::fs::write(path, input).expect("write case");
    let dataset = SdfDataset::open(path).expect("index");
    let ranges = (0..dataset.len())
        .map(|i| {
            let m = dataset.metadata(i).expect("indexed");
            format!("{}:{}", m.byte_offset, m.byte_len)
        })
        .collect();
    let text = std::str::from_utf8(input).expect("ASCII input");
    format!(
        "{}/{}/{}/{}/{}",
        join(framed),
        join(by_line),
        join(ranges),
        SdfRecordReader::new(text).count(),
        SdfReader::new(text).count()
    )
}

fn case(rng: &mut Rng, path: &Path) -> String {
    let count = rng.below(14);
    // Some inputs are mostly blank, so that blank tails and files are common.
    let pool = if rng.below(4) == 0 { 5 } else { LINES.len() };
    let mut input = Vec::new();
    let mut lines = Vec::new();
    for i in 0..count {
        let (kind, text) = LINES[rng.below(pool)];
        let newline = i + 1 < count || rng.below(3) != 0 || text.is_empty();
        input.extend_from_slice(text.as_bytes());
        if newline {
            input.push(b'\n');
        }
        lines.push(format!("{kind}{}", text.len() + usize::from(newline)));
    }
    // A small record limit refuses records but must not move their bounds.
    let limit = if rng.below(3) == 0 { 16 } else { 1 << 20 };

    let mut validator = SdfValidator::new(input.as_slice(), options(limit));
    let mut records = Vec::new();
    let mut checkpoints: Vec<SdfCheckpoint> = Vec::new();
    while let Some(record) = validator.next() {
        records.push(describe(&record, &input));
        checkpoints.push(validator.checkpoint());
    }
    let resumes: Vec<String> = checkpoints
        .iter()
        .map(|&at| {
            let rest = &input[(at.byte_offset as usize).min(input.len())..];
            SdfValidator::resume(rest, options(limit), at)
                .map(|record| describe(&record, &input))
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect();
    let checkpoints: Vec<String> = checkpoints
        .iter()
        .map(|c| format!("{}:{}:{}", c.next_index, c.byte_offset, c.line))
        .collect();
    format!(
        "{}|{}|{}|{}|{}",
        lines.join(","),
        records.join(","),
        checkpoints.join(","),
        resumes.join(";"),
        readers(&input, path)
    )
}

fn main() {
    let args: Vec<u64> = std::env::args()
        .skip(1)
        .map(|a| a.parse().expect("usage: sdf-diff-harness SEED CASES"))
        .collect();
    let [seed, cases] = args[..] else {
        panic!("usage: sdf-diff-harness SEED CASES");
    };
    let mut rng = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    let path = std::env::temp_dir().join(format!("sdf-diff-{}.sdf", std::process::id()));
    for _ in 0..cases {
        writeln!(out, "{}", case(&mut rng, &path)).expect("write stdout");
    }
    let _ = std::fs::remove_file(path);
}
