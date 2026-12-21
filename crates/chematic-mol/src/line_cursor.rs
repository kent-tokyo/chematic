//! Line cursor and line-numbered error display shared by format readers.

pub(crate) struct LineCursor<'a> {
    pub(crate) lines: Vec<&'a str>,
    /// Lines consumed so far, which is the 1-based number of the last one.
    pub(crate) index: usize,
}

impl<'a> LineCursor<'a> {
    pub(crate) fn new(input: &'a str) -> Self {
        Self {
            lines: input.lines().collect(),
            index: 0,
        }
    }

    pub(crate) fn here(&self) -> usize {
        self.index
    }

    /// The next line, or `None` at the end of the input.
    pub(crate) fn advance(&mut self) -> Option<&'a str> {
        let line = *self.lines.get(self.index)?;
        self.index += 1;
        Some(line)
    }

    /// The next line; the end of the input is an error.
    pub(crate) fn next_line<E>(
        &mut self,
        error: impl FnOnce(usize, String) -> E,
    ) -> Result<&'a str, E> {
        let index = self.index;
        self.advance()
            .ok_or_else(|| error(index, "unexpected end of file".to_string()))
    }
}

/// `label line N: message`, or `label: message` when `line` is 0.
pub(crate) fn fmt_line_error(
    f: &mut std::fmt::Formatter<'_>,
    label: &str,
    line: usize,
    message: &str,
) -> std::fmt::Result {
    if line == 0 {
        write!(f, "{label}: {message}")
    } else {
        write!(f, "{label} line {line}: {message}")
    }
}

#[cfg(test)]
mod tests {
    use super::LineCursor;

    #[test]
    fn end_of_input_reports_the_last_line_number() {
        let error = |line, message| (line, message);
        let mut cursor = LineCursor::new("a\nb\n");
        assert_eq!(cursor.next_line(error), Ok("a"));
        assert_eq!(cursor.advance(), Some("b"));
        assert_eq!(cursor.here(), 2);
        assert_eq!(cursor.advance(), None);
        assert_eq!(
            cursor.next_line(error),
            Err((2, "unexpected end of file".to_string()))
        );
    }
}
