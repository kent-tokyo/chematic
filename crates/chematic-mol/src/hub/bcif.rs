//! Hub reader for BinaryCIF (`bcif`): MessagePack and the column encodings
//! are decoded, the `atom_site`, `cell` and `symmetry` categories are turned
//! back into mmCIF, and the mmCIF reader takes over.

use std::collections::HashMap;
use std::fmt::Write as _;

use super::{HubOptions, HubStructure};

/// Deepest MessagePack nesting followed.
const MAX_DEPTH: usize = 32;
/// Most values one column may expand to.
const MAX_ROWS: usize = 5_000_000;

/// `None` when `id` is not this format. The text API carries base64.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "bcif").then(|| read_bytes(&super::cdx::base64_decode(text)?, o))
}

pub(super) fn read_bytes(bytes: &[u8], o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let root = Reader { bytes, at: 0 }.value(0)?;
    super::read_more::mmcif(&to_mmcif(&root)?, o)
}

// ------------------------------------------------------------- MessagePack

enum Value {
    Nil,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
    Bin(Vec<u8>),
    Array(Vec<Value>),
    Map(HashMap<String, Value>),
}

impl Value {
    fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Value::Map(m) => m.get(key),
            _ => None,
        }
    }

    fn field(&self, key: &str) -> Result<&Value, String> {
        self.get(key)
            .ok_or_else(|| format!("bcif: missing {key:?}"))
    }

    fn int(&self, key: &str) -> Result<i64, String> {
        match self.field(key)? {
            Value::Int(i) => Ok(*i),
            Value::Float(f) if f.fract() == 0.0 => Ok(*f as i64),
            Value::Bool(b) => Ok(i64::from(*b)),
            _ => Err(format!("bcif: {key:?} is not an integer")),
        }
    }

    fn float(&self, key: &str) -> Result<f64, String> {
        match self.field(key)? {
            Value::Int(i) => Ok(*i as f64),
            Value::Float(f) => Ok(*f),
            _ => Err(format!("bcif: {key:?} is not a number")),
        }
    }

    fn text(&self, key: &str) -> Result<&str, String> {
        match self.field(key)? {
            Value::Str(s) => Ok(s),
            _ => Err(format!("bcif: {key:?} is not a string")),
        }
    }

    fn bin(&self, key: &str) -> Result<&[u8], String> {
        match self.field(key)? {
            Value::Bin(b) => Ok(b),
            _ => Err(format!("bcif: {key:?} is not binary")),
        }
    }

    fn list(&self, key: &str) -> Result<&[Value], String> {
        match self.field(key)? {
            Value::Array(a) => Ok(a),
            _ => Err(format!("bcif: {key:?} is not an array")),
        }
    }
}

struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        let end = self.at.checked_add(n).filter(|&e| e <= self.bytes.len());
        let end = end.ok_or("bcif: file is truncated")?;
        let slice = &self.bytes[self.at..end];
        self.at = end;
        Ok(slice)
    }

    fn unsigned(&mut self, n: usize) -> Result<u64, String> {
        Ok(self
            .take(n)?
            .iter()
            .fold(0, |v, &b| (v << 8) | u64::from(b)))
    }

    fn signed(&mut self, n: usize) -> Result<i64, String> {
        let shift = 64 - 8 * n as u32;
        Ok(((self.unsigned(n)? << shift) as i64) >> shift)
    }

    fn sized(&mut self, n: usize) -> Result<usize, String> {
        usize::try_from(self.unsigned(n)?).map_err(|_| "bcif: length too large".into())
    }

    fn string(&mut self, n: usize) -> Result<Value, String> {
        let text = std::str::from_utf8(self.take(n)?).map_err(|_| "bcif: string is not UTF-8")?;
        Ok(Value::Str(text.to_string()))
    }

    fn array(&mut self, n: usize, depth: usize) -> Result<Value, String> {
        // Never allocate from a declared count: every item takes a byte.
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(self.value(depth + 1)?);
        }
        Ok(Value::Array(out))
    }

    fn map(&mut self, n: usize, depth: usize) -> Result<Value, String> {
        let mut out = HashMap::new();
        for _ in 0..n {
            let Value::Str(key) = self.value(depth + 1)? else {
                return Err("bcif: map key is not a string".into());
            };
            out.insert(key, self.value(depth + 1)?);
        }
        Ok(Value::Map(out))
    }

    fn value(&mut self, depth: usize) -> Result<Value, String> {
        if depth > MAX_DEPTH {
            return Err("bcif: nested too deeply".into());
        }
        let tag = self.take(1)?[0];
        Ok(match tag {
            0x00..=0x7f => Value::Int(i64::from(tag)),
            0x80..=0x8f => self.map(usize::from(tag & 0x0f), depth)?,
            0x90..=0x9f => self.array(usize::from(tag & 0x0f), depth)?,
            0xa0..=0xbf => self.string(usize::from(tag & 0x1f))?,
            0xc0 => Value::Nil,
            0xc2 | 0xc3 => Value::Bool(tag == 0xc3),
            0xc4..=0xc6 => {
                let n = self.sized(1 << (tag - 0xc4))?;
                Value::Bin(self.take(n)?.to_vec())
            }
            0xca => Value::Float(f64::from(f32::from_bits(self.unsigned(4)? as u32))),
            0xcb => Value::Float(f64::from_bits(self.unsigned(8)?)),
            0xcc..=0xcf => Value::Int(
                i64::try_from(self.unsigned(1 << (tag - 0xcc))?)
                    .map_err(|_| "bcif: integer too large")?,
            ),
            0xd0..=0xd3 => Value::Int(self.signed(1 << (tag - 0xd0))?),
            0xd9..=0xdb => {
                let n = self.sized(1 << (tag - 0xd9))?;
                self.string(n)?
            }
            0xdc | 0xdd => {
                let n = self.sized(if tag == 0xdc { 2 } else { 4 })?;
                self.array(n, depth)?
            }
            0xde | 0xdf => {
                let n = self.sized(if tag == 0xde { 2 } else { 4 })?;
                self.map(n, depth)?
            }
            0xe0..=0xff => Value::Int(i64::from(tag as i8)),
            other => return Err(format!("bcif: unsupported MessagePack type {other:#x}")),
        })
    }
}

// ------------------------------------------------------------- encodings

enum Column {
    Int(Vec<i64>),
    Float(Vec<f64>),
    Text(Vec<Option<String>>),
}

/// A `ByteArray` of the given type code (little-endian).
fn byte_array(bytes: &[u8], code: i64) -> Result<Column, String> {
    let width = match code {
        1 | 4 => 1,
        2 | 5 => 2,
        3 | 6 | 32 => 4,
        33 => 8,
        other => return Err(format!("bcif: unknown ByteArray type {other}")),
    };
    if bytes.len() & (width - 1) != 0 || bytes.len() / width > MAX_ROWS {
        return Err("bcif: bad ByteArray length".into());
    }
    let words = bytes
        .chunks_exact(width)
        .map(|c| c.iter().rev().fold(0u64, |v, &b| (v << 8) | u64::from(b)));
    Ok(match code {
        1 => Column::Int(words.map(|w| i64::from(w as i8)).collect()),
        2 => Column::Int(words.map(|w| i64::from(w as i16)).collect()),
        3 => Column::Int(words.map(|w| i64::from(w as i32)).collect()),
        32 => Column::Float(words.map(|w| f64::from(f32::from_bits(w as u32))).collect()),
        33 => Column::Float(words.map(f64::from_bits).collect()),
        _ => Column::Int(words.map(|w| w as i64).collect()),
    })
}

fn integers(c: Column) -> Result<Vec<i64>, String> {
    match c {
        Column::Int(v) => Ok(v),
        _ => Err("bcif: an integer encoding over non-integers".into()),
    }
}

fn run_length(values: &[i64]) -> Result<Column, String> {
    let mut out = Vec::new();
    for pair in values.as_chunks::<2>().0 {
        let count = usize::try_from(pair[1])
            .ok()
            .filter(|&n| n <= MAX_ROWS - out.len())
            .ok_or("bcif: bad run length")?;
        out.extend(std::iter::repeat_n(pair[0], count));
    }
    Ok(Column::Int(out))
}

/// Undo `IntegerPacking`: limit values continue into the next one.
fn unpack(values: &[i64], byte_count: i64, unsigned: bool) -> Result<Column, String> {
    let (upper, lower) = match (byte_count, unsigned) {
        (1, false) => (i64::from(i8::MAX), i64::from(i8::MIN)),
        (2, false) => (i64::from(i16::MAX), i64::from(i16::MIN)),
        (1, true) => (i64::from(u8::MAX), 0),
        (2, true) => (i64::from(u16::MAX), 0),
        _ => return Err("bcif: unsupported IntegerPacking width".into()),
    };
    let mut out = Vec::new();
    let mut sum = 0i64;
    for &v in values {
        sum = sum.saturating_add(v);
        if v != upper && (unsigned || v != lower) {
            out.push(sum);
            sum = 0;
        }
    }
    Ok(Column::Int(out))
}

/// Undo one encoding step.
fn undo(data: Column, e: &Value) -> Result<Column, String> {
    Ok(match e.text("kind")? {
        "FixedPoint" => {
            let factor = e.float("factor")?;
            Column::Float(
                integers(data)?
                    .into_iter()
                    .map(|v| v as f64 / factor)
                    .collect(),
            )
        }
        "IntervalQuantization" => {
            let (min, max) = (e.float("min")?, e.float("max")?);
            let steps = (e.int("numSteps")? - 1).max(1) as f64;
            let delta = (max - min) / steps;
            Column::Float(
                integers(data)?
                    .into_iter()
                    .map(|v| min + v as f64 * delta)
                    .collect(),
            )
        }
        "RunLength" => run_length(&integers(data)?)?,
        "Delta" => {
            let mut at = e.int("origin")?;
            Column::Int(
                integers(data)?
                    .into_iter()
                    .map(|v| {
                        at = at.saturating_add(v);
                        at
                    })
                    .collect(),
            )
        }
        "IntegerPacking" => unpack(
            &integers(data)?,
            e.int("byteCount")?,
            e.int("isUnsigned")? != 0,
        )?,
        other => return Err(format!("bcif: unknown encoding {other:?}")),
    })
}

/// Decode `{data, encoding}`; encodings were applied first to last.
fn decode(node: &Value, depth: usize) -> Result<Column, String> {
    decode_bytes(node.bin("data")?, node.list("encoding")?, depth)
}

fn decode_bytes(bytes: &[u8], encodings: &[Value], depth: usize) -> Result<Column, String> {
    let (last, rest) = encodings.split_last().ok_or("bcif: no encoding")?;
    if depth > 4 {
        return Err("bcif: string encodings nested".into());
    }
    let mut column = match last.text("kind")? {
        "ByteArray" => byte_array(bytes, last.int("type")?)?,
        "StringArray" => string_array(bytes, last, depth)?,
        other => return Err(format!("bcif: {other:?} cannot end an encoding chain")),
    };
    for e in rest.iter().rev() {
        column = undo(column, e)?;
    }
    Ok(column)
}

fn string_array(bytes: &[u8], e: &Value, depth: usize) -> Result<Column, String> {
    let all = e.text("stringData")?;
    let offsets = integers(decode_bytes(
        e.bin("offsets")?,
        e.list("offsetEncoding")?,
        depth + 1,
    )?)?;
    let strings = offsets
        .windows(2)
        .map(|w| {
            let range = usize::try_from(w[0]).ok()?..usize::try_from(w[1]).ok()?;
            all.get(range)
        })
        .collect::<Option<Vec<_>>>()
        .ok_or("bcif: bad string offsets")?;
    let indices = integers(decode_bytes(bytes, e.list("dataEncoding")?, depth + 1)?)?;
    let values = indices
        .into_iter()
        .map(|i| {
            usize::try_from(i)
                .ok()
                .and_then(|i| strings.get(i))
                .map(|s| (*s).to_string())
        })
        .collect();
    Ok(Column::Text(values))
}

// ------------------------------------------------------------- mmCIF text

/// A value as an mmCIF token.
fn token(value: &str) -> String {
    let plain = !value.is_empty()
        && !value.starts_with(['_', '#', '$', '\'', '"', '[', ']', ';'])
        && !value.contains(char::is_whitespace)
        && !matches!(value, "." | "?")
        && !value.to_ascii_lowercase().starts_with("data_")
        && !value.to_ascii_lowercase().starts_with("loop_")
        && !value.to_ascii_lowercase().starts_with("save_");
    if plain {
        value.to_string()
    } else if value.contains('"') {
        format!("'{}'", value.replace(['\n', '\r'], " "))
    } else {
        format!("\"{}\"", value.replace(['\n', '\r'], " "))
    }
}

/// The column's values as tokens, `.` or `?` where the mask says so.
fn column_tokens(column: &Value, rows: usize) -> Result<Vec<String>, String> {
    let values: Vec<Option<String>> = match decode(column.field("data")?, 0)? {
        Column::Int(v) => v.into_iter().map(|x| Some(x.to_string())).collect(),
        Column::Float(v) => v.into_iter().map(|x| Some(format!("{x}"))).collect(),
        Column::Text(v) => v,
    };
    let mask = match column.get("mask") {
        Some(Value::Nil) | None => Vec::new(),
        Some(m) => integers(decode(m, 0)?)?,
    };
    if values.len() != rows || !(mask.is_empty() || mask.len() == rows) {
        return Err("bcif: column length does not match rowCount".into());
    }
    Ok(values
        .into_iter()
        .enumerate()
        .map(|(i, v)| match (mask.get(i), v) {
            (Some(1), _) | (_, None) => ".".into(),
            (Some(2), _) => "?".into(),
            (_, Some(v)) => token(&v),
        })
        .collect())
}

fn category(out: &mut String, c: &Value) -> Result<(), String> {
    let name = c.text("name")?.trim_start_matches('_');
    if !matches!(name, "atom_site" | "cell" | "symmetry") {
        return Ok(());
    }
    let rows = usize::try_from(c.int("rowCount")?)
        .ok()
        .filter(|&n| n <= MAX_ROWS)
        .ok_or("bcif: bad rowCount")?;
    let mut names = Vec::new();
    let mut columns = Vec::new();
    for column in c.list("columns")? {
        names.push(column.text("name")?);
        columns.push(column_tokens(column, rows)?);
    }
    if rows == 1 && name != "atom_site" {
        for (n, v) in names.iter().zip(&columns) {
            let _ = writeln!(out, "_{name}.{n} {}", v[0]);
        }
    } else if rows > 0 {
        out.push_str("loop_\n");
        for n in &names {
            let _ = writeln!(out, "_{name}.{n}");
        }
        for row in 0..rows {
            for column in &columns {
                out.push_str(&column[row]);
                out.push(' ');
            }
            out.push('\n');
        }
    }
    Ok(())
}

/// The first data block with an `atom_site` category, as mmCIF.
fn to_mmcif(root: &Value) -> Result<String, String> {
    let blocks = root.list("dataBlocks")?;
    let block = blocks
        .iter()
        .find(|b| {
            b.list("categories").is_ok_and(|c| {
                c.iter().any(|c| {
                    c.text("name")
                        .is_ok_and(|n| n.trim_start_matches('_') == "atom_site")
                })
            })
        })
        .ok_or("bcif: no atom_site category")?;
    let mut out = String::from("data_bcif\n");
    for c in block.list("categories")? {
        category(&mut out, c)?;
    }
    Ok(out)
}
