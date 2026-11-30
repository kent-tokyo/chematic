//! Formatted checkpoint writer.

use std::fmt::Write as _;

use super::{FchkError, FchkLimits, FchkRecord, FchkValue, error, real_value};

/// Write a record in Gaussian's layout. Real tokens are written as stored,
/// right-aligned (22 columns for a scalar, 16 in arrays), so a file read by
/// [`super::parse_fchk`] is reproduced byte for byte. Refused: names over 40
/// columns, tokens wider than their field, non-finite reals, character
/// values over 12 columns, and title or job lines containing a newline.
pub fn write_fchk(record: &FchkRecord) -> Result<String, FchkError> {
    validate(record, &FchkLimits::default())?;
    let mut out = String::new();
    out.push_str(&record.title);
    out.push('\n');
    out.push_str(&record.job_line);
    out.push('\n');
    for section in &record.sections {
        let code = section.value.type_code();
        let _ = write!(out, "{:<40}   {code}", section.name);
        match &section.value {
            FchkValue::Integer(v) => {
                let _ = writeln!(out, "     {v:>12}");
            }
            FchkValue::Real(token) => {
                let _ = writeln!(out, "     {token:>22}");
            }
            FchkValue::Character(text) => {
                let _ = writeln!(out, "     {text}");
            }
            FchkValue::Logical(v) => {
                let _ = writeln!(out, "     {:>12}", if *v { 'T' } else { 'F' });
            }
            FchkValue::IntegerArray(values) => {
                array_header(&mut out, values.len());
                rows(&mut out, values, 6, |out, v| {
                    let _ = write!(out, "{v:>12}");
                });
            }
            FchkValue::RealArray(tokens) => {
                array_header(&mut out, tokens.len());
                rows(&mut out, tokens, 5, |out, t| {
                    let _ = write!(out, "{t:>16}");
                });
            }
            FchkValue::CharacterArray(chunks) => {
                array_header(&mut out, chunks.len());
                rows(&mut out, chunks, 5, |out, c| {
                    let _ = write!(out, "{c:<12}");
                });
            }
            FchkValue::LogicalArray(values) => {
                array_header(&mut out, values.len());
                rows(&mut out, values, 72, |out, v| {
                    out.push(if *v { 'T' } else { 'F' });
                });
            }
        }
    }
    Ok(out)
}

fn array_header(out: &mut String, count: usize) {
    let _ = writeln!(out, "   N={count:>12}");
}

fn rows<T>(out: &mut String, values: &[T], per_line: usize, mut item: impl FnMut(&mut String, &T)) {
    for row in values.chunks(per_line) {
        for value in row {
            item(out, value);
        }
        out.push('\n');
    }
}

/// Check that `record` can be written back in Gaussian's layout.
pub(super) fn validate(record: &FchkRecord, limits: &FchkLimits) -> Result<(), FchkError> {
    for (label, text) in [("title", &record.title), ("job line", &record.job_line)] {
        if text.contains(['\n', '\r']) {
            return Err(error(0, format!("{label} contains a line break")));
        }
    }
    if record.sections.len() > limits.max_sections {
        return Err(error(0, "section limit exceeded"));
    }
    for section in &record.sections {
        let name = &section.name;
        let fail = |message: String| error(0, format!("section '{name}': {message}"));
        if name.is_empty()
            || name.chars().count() > 40
            || !name.is_ascii()
            || name.ends_with(' ')
            || name.contains(['\n', '\r'])
        {
            return Err(fail(
                "name must be 1-40 ASCII columns without trailing space".into(),
            ));
        }
        match &section.value {
            FchkValue::Integer(v) => fits(&v.to_string(), 12).map_err(fail)?,
            FchkValue::Real(token) => real_token(token, 22).map_err(fail)?,
            FchkValue::Character(text) => character(text).map_err(fail)?,
            FchkValue::Logical(_) => {}
            FchkValue::IntegerArray(values) => {
                length(values.len(), limits).map_err(fail)?;
                for v in values {
                    fits(&v.to_string(), 11).map_err(fail)?;
                }
            }
            FchkValue::RealArray(tokens) => {
                length(tokens.len(), limits).map_err(fail)?;
                for token in tokens {
                    real_token(token, 15).map_err(fail)?;
                }
            }
            FchkValue::CharacterArray(chunks) => {
                length(chunks.len(), limits).map_err(fail)?;
                for chunk in chunks {
                    character(chunk).map_err(fail)?;
                }
            }
            FchkValue::LogicalArray(values) => length(values.len(), limits).map_err(fail)?,
        }
    }
    Ok(())
}

fn length(len: usize, limits: &FchkLimits) -> Result<(), String> {
    if len > limits.max_array_len {
        Err("array length limit exceeded".into())
    } else {
        Ok(())
    }
}

/// Array items need a separating blank, so their text gets one column
/// less than the field.
fn fits(text: &str, width: usize) -> Result<(), String> {
    if text.len() > width {
        Err(format!("value '{text}' is wider than {width} columns"))
    } else {
        Ok(())
    }
}

fn real_token(token: &str, width: usize) -> Result<(), String> {
    if token.contains(char::is_whitespace) {
        return Err(format!("real token '{token}' contains whitespace"));
    }
    real_value(token, 0).map_err(|e| e.message)?;
    fits(token, width)
}

fn character(text: &str) -> Result<(), String> {
    if !text.is_ascii() || text.len() > 12 || text.contains(['\n', '\r']) {
        Err(format!(
            "character value '{text}' must be at most 12 ASCII columns"
        ))
    } else {
        Ok(())
    }
}
