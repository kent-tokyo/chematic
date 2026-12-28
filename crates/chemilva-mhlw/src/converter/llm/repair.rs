//! Repair of the almost-JSON that models return.

use serde_json::Value;

pub(crate) fn strip_code_fences(text: &str) -> String {
    let text = text.trim();
    let text = if let Some(rest) = text.strip_prefix("```json") {
        rest.trim_start_matches(['\n', '\r', ' '])
    } else if let Some(rest) = text.strip_prefix("```") {
        rest.trim_start_matches(['\n', '\r', ' '])
    } else {
        text
    };
    text.strip_suffix("```").unwrap_or(text).trim().to_string()
}

/// Remove stray `]` characters that appear inside an object `{…}` context.
///
/// Some LLM outputs produce `"key": "value"]` instead of the correct `"key": "value"`
/// because the model accidentally emits a closing bracket without the matching `[`.
/// Example: `"HazardousReactions": { "FullText": "no known reactions"] }` should be
/// `"HazardousReactions": { "FullText": "no known reactions" }`.
///
/// The algorithm uses a context stack (`{` pushes `}`, `[` pushes `]`) and drops any
/// `]` whose matching `[` is absent — i.e. when the current stack top is `}`, not `]`.
pub(super) fn fix_stray_brackets(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut stack: Vec<char> = Vec::new();
    let mut in_string = false;
    let mut prev_backslash = false;

    for c in s.chars() {
        if prev_backslash {
            prev_backslash = false;
            out.push(c);
            continue;
        }
        if c == '\\' && in_string {
            prev_backslash = true;
            out.push(c);
            continue;
        }
        if c == '"' {
            in_string = !in_string;
            out.push(c);
            continue;
        }
        if in_string {
            out.push(c);
            continue;
        }
        match c {
            '{' => {
                stack.push('}');
                out.push(c);
            }
            '[' => {
                stack.push(']');
                out.push(c);
            }
            '}' => {
                if stack.last() == Some(&'}') {
                    stack.pop();
                }
                out.push(c);
            }
            ']' => {
                if stack.last() == Some(&']') {
                    stack.pop();
                    out.push(c);
                }
                // else: stray `]` inside object context — silently drop it.
            }
            _ => {
                out.push(c);
            }
        }
    }
    out
}

/// Insert missing commas between adjacent JSON objects/arrays in an array.
///
/// LLMs occasionally emit `} {` or `}\n{` (two consecutive objects without a comma).
/// This pass inserts `,` between `}` and `{` (or `]` and `[`) when outside a string.
pub(super) fn fix_missing_commas(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 16);
    let mut in_string = false;
    let mut prev_backslash = false;
    let chars: Vec<char> = s.chars().collect();
    let n = chars.len();

    for i in 0..n {
        let c = chars[i];
        if prev_backslash {
            prev_backslash = false;
            out.push(c);
            continue;
        }
        if c == '\\' && in_string {
            prev_backslash = true;
            out.push(c);
            continue;
        }
        if c == '"' {
            in_string = !in_string;
            out.push(c);
            continue;
        }
        if !in_string && (c == '{' || c == '[') {
            // Look back through whitespace for a closing `}` or `]`.
            let mut j = out.len();
            while j > 0 && matches!(out.as_bytes()[j - 1], b' ' | b'\t' | b'\n' | b'\r') {
                j -= 1;
            }
            if j > 0 && matches!(out.as_bytes()[j - 1], b'}' | b']') {
                out.insert(j, ',');
            }
        }
        out.push(c);
    }
    out
}

/// Remove trailing commas before `}` / `]` without corrupting string values.
///
/// Uses a byte-level state machine to track whether we are inside a JSON string
/// (honoring `\"` escape sequences), so a value like `"ends here,}"` is preserved.
pub(super) fn remove_trailing_commas(s: &str) -> String {
    let bytes = s.as_bytes();
    let len = bytes.len();
    let mut out: Vec<u8> = Vec::with_capacity(len);
    let mut i = 0;
    let mut in_string = false;
    while i < len {
        let b = bytes[i];
        match (in_string, b) {
            // Inside a string: pass escape sequences through unchanged.
            (true, b'\\') => {
                out.push(b);
                i += 1;
                if i < len {
                    out.push(bytes[i]);
                    i += 1;
                }
            }
            // Closing quote.
            (true, b'"') => {
                in_string = false;
                out.push(b);
                i += 1;
            }
            // Any other byte inside a string.
            (true, _) => {
                out.push(b);
                i += 1;
            }
            // Opening quote outside a string.
            (false, b'"') => {
                in_string = true;
                out.push(b);
                i += 1;
            }
            // Comma outside a string: emit only if the next non-whitespace byte is
            // not `}` or `]` (trailing-comma elimination).
            (false, b',') => {
                let mut j = i + 1;
                while j < len && matches!(bytes[j], b' ' | b'\t' | b'\n' | b'\r') {
                    j += 1;
                }
                if j < len && (bytes[j] == b'}' || bytes[j] == b']') {
                    i += 1; // skip the trailing comma
                } else {
                    out.push(b);
                    i += 1;
                }
            }
            // All other bytes outside a string.
            (false, _) => {
                out.push(b);
                i += 1;
            }
        }
    }
    // SAFETY: we only removed ASCII bytes (`,`) from valid UTF-8 input, so the
    // output is still valid UTF-8.
    unsafe { String::from_utf8_unchecked(out) }
}

/// Attempt lightweight repair of truncated or malformed JSON before parsing.
///
/// Handles:
/// - Trailing commas before `}` or `]` (common in LLM output)
/// - Unclosed strings due to mid-value truncation
/// - Unclosed braces/brackets due to context-limit truncation
pub(super) fn repair_json(s: &str) -> String {
    // Run the string-aware trailing-comma remover to a fixpoint (handles
    // pathological inputs like `[1,2,,]` that need multiple passes).
    let mut s = s.to_string();
    for _ in 0..10 {
        let next = remove_trailing_commas(&s);
        if next == s {
            break;
        }
        s = next;
    }

    // Close unclosed braces/brackets using a stack; also detect truncated strings.
    let mut stack: Vec<char> = Vec::new();
    let mut in_string = false;
    let mut prev_backslash = false;
    for c in s.chars() {
        if prev_backslash {
            prev_backslash = false;
            continue;
        }
        if c == '\\' && in_string {
            prev_backslash = true;
            continue;
        }
        if c == '"' {
            in_string = !in_string;
            continue;
        }
        if in_string {
            continue;
        }
        match c {
            '{' => stack.push('}'),
            '[' => stack.push(']'),
            '}' | ']' => {
                stack.pop();
            }
            _ => {}
        }
    }
    // If output was truncated mid-string, close the string first.
    if in_string {
        s.push('"');
    }
    for closer in stack.iter().rev() {
        s.push(*closer);
    }
    s
}

// ---------------------------------------------------------------------------
// Unescaped-quote fixer
// ---------------------------------------------------------------------------

/// Scan JSON text character-by-character and escape any `"` that appears
/// *inside* a string value (i.e. after the opening `"` but before the closing `"`
/// that is followed by `:`, `,`, `}`, or `]`).
///
/// This handles cases where the LLM outputs source-document quotation like
/// `"参見"第8部分"内容"` instead of `"参見\"第8部分\"内容"`.
///
/// The heuristic is conservative: only escape `"` when it is clearly inside a
/// JSON string (not a legitimate delimiter) — specifically when the scanner
/// encounters a `"` that is not preceded by `\` while `in_string == true`.
///
/// Because LLMs always emit the structural tokens (`:`, `,`, `{`, `}`, `[`, `]`)
/// as ASCII, we can reliably detect delimiter vs. content quotes by checking what
/// follows: a lone `"` whose next non-whitespace character is NOT one of those
/// structural tokens is treated as content and gets escaped.
pub(super) fn fix_unescaped_quotes(s: &str) -> String {
    let chars: Vec<char> = s.chars().collect();
    let n = chars.len();
    let mut out = String::with_capacity(s.len() + 64);
    let mut i = 0;
    let mut in_string = false;
    let mut prev_backslash = false;
    // Set to true after processing the second `\` of a `\\` escape sequence.
    // A `"` immediately following `\\` cannot be a value-closing delimiter
    // because JSON value strings end with `,`, `}`, `]`, or newline — never `:`.
    let mut after_double_backslash = false;

    while i < n {
        let c = chars[i];
        let was_after_double_backslash = after_double_backslash;
        after_double_backslash = false;

        if prev_backslash {
            prev_backslash = false;
            if c == '\\' {
                after_double_backslash = true;
            }
            out.push(c);
            i += 1;
            continue;
        }

        if c == '\\' {
            prev_backslash = true;
            out.push(c);
            i += 1;
            continue;
        }

        if c == '"' {
            if !in_string {
                // Opening delimiter — begin string
                in_string = true;
                out.push(c);
            } else {
                // Could be closing delimiter or unescaped content quote.
                // Peek at what follows (skip whitespace).
                let mut j = i + 1;
                while j < n && (chars[j] == ' ' || chars[j] == '\t') {
                    j += 1;
                }
                let next = chars.get(j).copied().unwrap_or('\0');
                // After `\\`, a `"` followed by `:` is still a content quote:
                // value-closing `"` is always followed by `,`, `}`, `]`, or newline.
                let is_closing = if was_after_double_backslash {
                    matches!(next, ',' | '}' | ']' | '\n' | '\r' | '\0')
                } else {
                    matches!(next, ':' | ',' | '}' | ']' | '\n' | '\r' | '\0')
                };
                if is_closing {
                    in_string = false;
                    out.push(c);
                } else {
                    // Non-structural character follows → unescaped content quote.
                    out.push('\\');
                    out.push('"');
                }
            }
        } else {
            out.push(c);
        }
        i += 1;
    }
    out
}

// ---------------------------------------------------------------------------
// JSON field normalisation
// ---------------------------------------------------------------------------

/// Normalise JSON values that the LLM occasionally returns as arrays instead of strings.
///
/// The MHLW schema defines many fields (e.g. `FullText` inside section objects,
/// `Substance`, `ReactivityDescription`) as `String`, but LLMs sometimes emit them
/// as `["str1", "str2"]`.  This function converts such arrays to `"str1\nstr2"`,
/// *except* when the enclosing key is `AdditionalInfo` — where `FullText` is
/// intentionally `Vec<String>` per the schema.
pub(super) fn normalize_string_fields(val: &mut Value, inside_additional_info: bool) {
    match val {
        Value::Object(map) => {
            // These keys are `String` in the schema but LLMs sometimes emit arrays.
            if !inside_additional_info {
                for key in &[
                    "FullText",
                    "Substance",
                    "ReactivityDescription",
                    "StabilityDescription",
                    "ConditionsToAvoid",
                    "MaterialsToAvoid",
                ] {
                    if let Some(v) = map.get_mut(*key) {
                        coerce_array_of_strings_to_string(v);
                    }
                }
                // These keys are plain `String` in the schema but LLMs sometimes return
                // them as AdditionalInfo objects, e.g. {"AdditionalInfo":{"FullText":["text"]}}.
                for key in &["Colour", "Odour", "PhysicalState"] {
                    if let Some(v) = map.get_mut(*key) {
                        coerce_obj_to_string(v);
                    }
                }
            }
            // Recurse; mark the subtree when entering an AdditionalInfo object.
            for (k, child) in map.iter_mut() {
                normalize_string_fields(child, k == "AdditionalInfo");
            }
        }
        Value::Array(items) => {
            for item in items.iter_mut() {
                normalize_string_fields(item, inside_additional_info);
            }
        }
        _ => {}
    }
}

/// Extract a plain text string from a JSON value that may be a bare string,
/// a string array, or an object wrapping either of those under "FullText" or
/// "AdditionalInfo.FullText".  Returns `None` if no text can be extracted.
pub(super) fn extract_text_from_value(val: &Value) -> Option<String> {
    match val {
        Value::String(s) if !s.trim().is_empty() => Some(s.clone()),
        Value::Array(items) => {
            let joined: String = items
                .iter()
                .filter_map(|v| v.as_str())
                .filter(|s| !s.trim().is_empty())
                .collect::<Vec<_>>()
                .join("\n");
            if joined.is_empty() {
                None
            } else {
                Some(joined)
            }
        }
        Value::Object(map) => {
            // Try FullText directly in this object.
            if let Some(ft) = map.get("FullText") {
                if let Some(s) = extract_text_from_value(ft) {
                    return Some(s);
                }
            }
            // Try AdditionalInfo.FullText.
            if let Some(ai) = map.get("AdditionalInfo").and_then(|v| v.as_object()) {
                if let Some(ft) = ai.get("FullText") {
                    if let Some(s) = extract_text_from_value(ft) {
                        return Some(s);
                    }
                }
            }
            None
        }
        _ => None,
    }
}

/// If `val` is a JSON object that wraps text (via FullText / AdditionalInfo),
/// replace it with a plain JSON string.  Leaves non-object values unchanged.
pub(super) fn coerce_obj_to_string(val: &mut Value) {
    if val.is_object() {
        if let Some(text) = extract_text_from_value(val) {
            *val = Value::String(text);
        }
    }
}

/// If `val` is a non-empty array of JSON strings, replace it with the items
/// joined by `"\n"`.  Leaves other value types unchanged.
pub(super) fn coerce_array_of_strings_to_string(val: &mut Value) {
    if let Value::Array(items) = val {
        if !items.is_empty() && items.iter().all(|v| v.is_string()) {
            let joined = items
                .iter()
                .filter_map(|v| v.as_str())
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join("\n");
            *val = Value::String(joined);
        }
    }
}

// ---------------------------------------------------------------------------
// SDS extraction
// ---------------------------------------------------------------------------
