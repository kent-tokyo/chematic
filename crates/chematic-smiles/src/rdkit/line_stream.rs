//! `std::getline` and RDKit `getLine` behavior for compatibility readers.

/// A string stream with byte offsets, EOF tracking and optional seeking.
pub(super) struct LineStream<'a> {
    pub(super) text: &'a str,
    pub(super) pos: usize,
    pub(super) eof: bool,
}

impl<'a> LineStream<'a> {
    /// Return the next line, removing an LF and one trailing CR when present.
    pub(super) fn get_line(&mut self) -> &'a str {
        if self.pos >= self.text.len() {
            self.eof = true;
            return "";
        }
        let rest = &self.text[self.pos..];
        let line = match rest.find('\n') {
            Some(i) => {
                self.pos += i + 1;
                &rest[..i]
            }
            None => {
                self.pos = self.text.len();
                self.eof = true;
                rest
            }
        };
        line.strip_suffix('\r').unwrap_or(line)
    }

    /// Restore a previously saved byte offset and clear the EOF flag.
    pub(super) fn seek(&mut self, pos: usize) {
        self.pos = pos;
        self.eof = false;
    }
}

#[cfg(test)]
mod tests {
    use super::LineStream;

    fn stream(text: &str) -> LineStream<'_> {
        LineStream {
            text,
            pos: 0,
            eof: false,
        }
    }

    #[test]
    fn eof_is_set_on_failed_read_or_unterminated_last_line() {
        let mut empty = stream("");
        assert!(!empty.eof);
        assert_eq!(empty.get_line(), "");
        assert!(empty.eof);
        let mut terminated = stream("a\n");
        assert_eq!(terminated.get_line(), "a");
        assert!(!terminated.eof);
        assert_eq!(terminated.get_line(), "");
        assert!(terminated.eof);
        let mut unterminated = stream("a");
        assert_eq!(unterminated.get_line(), "a");
        assert!(unterminated.eof);
    }

    #[test]
    fn handles_blank_crlf_unicode_and_single_trailing_cr() {
        let mut input = stream("\n鳥\r\nvalue\r\r\nlast\r");
        assert_eq!(input.get_line(), "");
        assert_eq!(input.get_line(), "鳥");
        assert_eq!(input.get_line(), "value\r");
        assert_eq!(input.get_line(), "last");
        assert!(input.eof);
    }

    #[test]
    fn seek_restores_saved_byte_offsets_and_clears_eof() {
        let mut input = stream("鳥\r\nnext");
        assert_eq!(input.get_line(), "鳥");
        let saved = input.pos;
        assert_eq!(saved, "鳥\r\n".len());
        assert_eq!(input.get_line(), "next");
        assert!(input.eof);
        input.seek(saved);
        assert!(!input.eof);
        assert_eq!(input.get_line(), "next");
        input.seek(0);
        assert_eq!(input.get_line(), "鳥");
    }
}
