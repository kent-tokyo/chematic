//! Shared line and output-size checks for text formats.

/// Check bytes and forbidden Unicode control characters, allowing tabs.
pub(crate) fn invalid_line(line: &str, max_line_len: usize) -> bool {
    line.len() > max_line_len || line.chars().any(|c| c.is_control() && c != '\t')
}

/// Append a newline-terminated line only when both limits allow it.
pub(crate) fn append_line(
    out: &mut String,
    line: &str,
    max_line_len: usize,
    max_bytes: usize,
) -> bool {
    if line.len() > max_line_len
        || out.len().saturating_add(line.len()).saturating_add(1) > max_bytes
    {
        return false;
    }
    out.push_str(line);
    out.push('\n');
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn input_line_limits_count_bytes_and_allow_only_tab_control() {
        assert!(!invalid_line("a\tb", 3));
        assert!(!invalid_line("鳥", 3));
        assert!(invalid_line("鳥", 2));
        assert!(invalid_line("a\nb", 3));
        assert!(invalid_line("a\0b", 3));
        assert!(invalid_line("a\u{7f}b", 3));
    }

    #[test]
    fn append_enforces_exact_limits_without_partial_mutation() {
        let mut out = String::from("x\n");
        assert!(append_line(&mut out, "ab", 2, 5));
        assert_eq!(out, "x\nab\n");
        assert!(!append_line(&mut out, "z", 2, 6));
        assert_eq!(out, "x\nab\n");
        assert!(!append_line(&mut out, "鳥", 2, usize::MAX));
        assert_eq!(out, "x\nab\n");
        assert!(append_line(&mut out, "", 0, 6));
    }
}
