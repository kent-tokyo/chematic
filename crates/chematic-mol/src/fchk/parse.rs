//! Formatted checkpoint reader.

use super::{FchkError, FchkLimits, FchkRecord, FchkSection, FchkValue, error, real_value};

/// Read a formatted checkpoint with default limits.
pub fn parse_fchk(input: &str) -> Result<FchkRecord, FchkError> {
    parse_fchk_with_limits(input, &FchkLimits::default())
}

/// Read a formatted checkpoint. Every section is kept in file order; a
/// malformed header, a non-numeric value, a short array or a Hollerith
/// section is refused with its line number.
pub fn parse_fchk_with_limits(input: &str, limits: &FchkLimits) -> Result<FchkRecord, FchkError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input
        .split('\n')
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .collect();
    // A final newline leaves one empty element.
    let end = if lines.last() == Some(&"") {
        lines.len() - 1
    } else {
        lines.len()
    };
    if end < 2 {
        return Err(error(end + 1, "missing title or job line"));
    }
    let mut record = FchkRecord {
        title: lines[0].to_string(),
        job_line: lines[1].to_string(),
        sections: Vec::new(),
    };
    let mut index = 2;
    while index < end {
        let line_number = index + 1;
        if lines[index].trim().is_empty() {
            index += 1;
            continue;
        }
        if record.sections.len() >= limits.max_sections {
            return Err(error(line_number, "section limit exceeded"));
        }
        let header = Header::parse(lines[index], line_number)?;
        index += 1;
        let value = match header.count {
            None => scalar(header.code, header.rest, line_number)?,
            Some(count) => {
                if count > limits.max_array_len {
                    return Err(error(line_number, "array length limit exceeded"));
                }
                let (value, used) = array(header.code, count, &lines[index..end], index + 1)?;
                index += used;
                value
            }
        };
        record.sections.push(FchkSection {
            name: header.name.to_string(),
            value,
        });
    }
    Ok(record)
}

struct Header<'a> {
    name: &'a str,
    code: char,
    /// `Some(N)` for an array section.
    count: Option<usize>,
    rest: &'a str,
}

impl<'a> Header<'a> {
    fn parse(line: &'a str, line_number: usize) -> Result<Self, FchkError> {
        let bad = || {
            error(
                line_number,
                "expected a section header (name, type, value or N=)",
            )
        };
        if !line.is_ascii() || line.len() < 45 {
            return Err(bad());
        }
        let name = line[..40].trim_end();
        if name.is_empty() || &line[40..43] != "   " {
            return Err(bad());
        }
        let code = line.as_bytes()[43] as char;
        if code == 'H' {
            return Err(error(
                line_number,
                "Hollerith (H) sections are not supported",
            ));
        }
        if !matches!(code, 'I' | 'R' | 'C' | 'L') {
            return Err(bad());
        }
        let tail = &line[44..];
        if let Some(count) = tail.strip_prefix("   N=") {
            let count = count
                .trim()
                .parse::<usize>()
                .map_err(|_| error(line_number, "invalid array length"))?;
            Ok(Self {
                name,
                code,
                count: Some(count),
                rest: "",
            })
        } else if let Some(rest) = tail.strip_prefix("     ") {
            Ok(Self {
                name,
                code,
                count: None,
                rest,
            })
        } else {
            Err(bad())
        }
    }
}

fn scalar(code: char, rest: &str, line: usize) -> Result<FchkValue, FchkError> {
    Ok(match code {
        'I' => FchkValue::Integer(integer(rest.trim(), line)?),
        'R' => {
            let token = rest.trim();
            real_value(token, line)?;
            FchkValue::Real(token.to_string())
        }
        'C' => FchkValue::Character(rest.trim_end().to_string()),
        _ => FchkValue::Logical(logical(rest.trim(), line)?),
    })
}

fn integer(token: &str, line: usize) -> Result<i64, FchkError> {
    token
        .parse()
        .map_err(|_| error(line, format!("invalid integer '{token}'")))
}

fn logical(token: &str, line: usize) -> Result<bool, FchkError> {
    match token {
        "T" => Ok(true),
        "F" => Ok(false),
        _ => Err(error(line, format!("invalid logical '{token}'"))),
    }
}

/// Parse `count` values of type `code` from `lines` (starting at 1-based
/// `first_line`); returns the value and the number of lines used.
fn array(
    code: char,
    count: usize,
    lines: &[&str],
    first_line: usize,
) -> Result<(FchkValue, usize), FchkError> {
    match code {
        'I' | 'R' => {
            let mut tokens: Vec<(&str, usize)> = Vec::with_capacity(count.min(1 << 20));
            let mut used = 0;
            while tokens.len() < count {
                let Some(line) = lines.get(used) else {
                    return Err(error(
                        first_line + used,
                        format!("array ends after {} of {count} values", tokens.len()),
                    ));
                };
                tokens.extend(line.split_whitespace().map(|t| (t, first_line + used)));
                used += 1;
            }
            if tokens.len() != count {
                return Err(error(
                    first_line + used - 1,
                    format!("array has {} values, header says {count}", tokens.len()),
                ));
            }
            let value = if code == 'I' {
                FchkValue::IntegerArray(
                    tokens
                        .iter()
                        .map(|&(t, l)| integer(t, l))
                        .collect::<Result<_, _>>()?,
                )
            } else {
                FchkValue::RealArray(
                    tokens
                        .iter()
                        .map(|&(t, l)| real_value(t, l).map(|_| t.to_string()))
                        .collect::<Result<_, _>>()?,
                )
            };
            Ok((value, used))
        }
        'C' => {
            let used = count.div_ceil(5);
            let rows = lines
                .get(..used)
                .ok_or_else(|| error(first_line + lines.len(), "character array is truncated"))?;
            let mut chunks = Vec::with_capacity(count);
            for (offset, row) in rows.iter().enumerate() {
                let want = (count - chunks.len()).min(5);
                if !row.is_ascii() || row.len() > 12 * want {
                    return Err(error(
                        first_line + offset,
                        format!("character row longer than {want} 12-column fields"),
                    ));
                }
                let padded = format!("{row:<width$}", width = 12 * want);
                chunks.extend((0..want).map(|k| padded[12 * k..12 * k + 12].to_string()));
            }
            Ok((FchkValue::CharacterArray(chunks), used))
        }
        _ => {
            let used = count.div_ceil(72);
            let rows = lines
                .get(..used)
                .ok_or_else(|| error(first_line + lines.len(), "logical array is truncated"))?;
            let mut values = Vec::with_capacity(count);
            for (offset, row) in rows.iter().enumerate() {
                for c in row.trim().chars() {
                    values.push(logical(&c.to_string(), first_line + offset)?);
                }
            }
            if values.len() != count {
                return Err(error(
                    first_line,
                    format!(
                        "logical array has {} values, header says {count}",
                        values.len()
                    ),
                ));
            }
            Ok((FchkValue::LogicalArray(values), used))
        }
    }
}
