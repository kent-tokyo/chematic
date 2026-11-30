//! V3000 S-group `DEFAULT` lines (`M  V30 DEFAULT CLASS=AA`): fields that
//! apply to every later S-group record that leaves the key out, as RDKit
//! reads them.

/// The fields of a `DEFAULT` record, without the `DEFAULT` keyword.
pub(super) fn read_defaults(payload: &str) -> Vec<String> {
    split_sgroup_fields(payload)
        .into_iter()
        .skip(1)
        .map(str::to_string)
        .collect()
}

/// `payload` with every default field whose key it does not set appended.
pub(super) fn apply_defaults(payload: &str, defaults: &[String]) -> String {
    let mut record = payload.to_string();
    for field in defaults {
        let key = field.split('=').next().unwrap_or_default();
        let present = split_sgroup_fields(&record)
            .iter()
            .any(|token| token.split('=').next() == Some(key));
        if !present {
            record.push(' ');
            record.push_str(field);
        }
    }
    record
}

/// Split an S-group record at whitespace outside parentheses and quotes.
fn split_sgroup_fields(payload: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut quoted, mut start) = (0usize, false, None);
    for (i, ch) in payload.char_indices() {
        match ch {
            '"' => quoted = !quoted,
            '(' if !quoted => depth += 1,
            ')' if !quoted => depth = depth.saturating_sub(1),
            _ => {}
        }
        if ch.is_whitespace() && depth == 0 && !quoted {
            if let Some(s) = start.take() {
                out.push(&payload[s..i]);
            }
        } else if start.is_none() {
            start = Some(i);
        }
    }
    if let Some(s) = start {
        out.push(&payload[s..]);
    }
    out
}
