//! Minimal checked CIF1 lexer. Quoted values retain their non-keyword status;
//! comments inside quoted/semicolon values are data, not stripped lines.
use super::{CcdError, CcdParseLimits, invalid};

#[derive(Clone, Copy)]
pub(crate) struct Token<'a> {
    pub value: &'a str,
    pub bare: bool,
}
impl AsRef<str> for Token<'_> {
    fn as_ref(&self) -> &str {
        self.value
    }
}

impl Token<'_> {
    pub fn keyword(&self, value: &str) -> bool {
        self.bare && self.value.eq_ignore_ascii_case(value)
    }
    pub fn tag(&self) -> bool {
        self.bare && self.value.starts_with('_')
    }
    pub fn control(&self) -> bool {
        if !self.bare {
            return false;
        }
        match self.value.as_bytes().first().map(u8::to_ascii_lowercase) {
            Some(b'_') => true,
            Some(b'l') => self.keyword("loop_"),
            Some(b's') => {
                self.keyword("stop_")
                    || self
                        .value
                        .get(..5)
                        .is_some_and(|s| s.eq_ignore_ascii_case("save_"))
            }
            Some(b'g') => self.keyword("global_"),
            Some(b'd') => self
                .value
                .get(..5)
                .is_some_and(|s| s.eq_ignore_ascii_case("data_")),
            _ => false,
        }
    }
}
fn quoted_end(bytes: &[u8], start: usize, quote: u8) -> Result<usize, CcdError> {
    let mut end = start;
    while end < bytes.len() {
        if bytes[end] == b'\n' || bytes[end] == b'\r' {
            return Err(invalid("multiline quoted value"));
        }
        if bytes[end] == quote && (end + 1 == bytes.len() || bytes[end + 1].is_ascii_whitespace()) {
            return Ok(end);
        }
        end += 1;
    }
    Err(invalid("unterminated quoted value"))
}
fn text_end(bytes: &[u8], start: usize) -> Result<usize, CcdError> {
    (start..bytes.len())
        .find(|&i| bytes[i] == b';' && i > 0 && bytes[i - 1] == b'\n')
        .ok_or_else(|| invalid("unterminated semicolon text"))
}
pub(crate) fn tokenize<'a>(
    input: &'a str,
    limits: &CcdParseLimits,
) -> Result<Vec<Token<'a>>, CcdError> {
    let bytes = input.as_bytes();
    let mut result = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if bytes[i] == b'#' {
            while i < bytes.len() && bytes[i] != b'\n' {
                i += 1;
            }
            continue;
        }
        if result.len() == limits.max_tokens {
            return Err(CcdError::ResourceLimit {
                resource: "tokens",
                limit: limits.max_tokens,
            });
        }
        let (start, end, bare) = if b"'\"".contains(&bytes[i]) {
            let start = i + 1;
            let end = quoted_end(bytes, start, bytes[i])?;
            i = end + 1;
            (start, end, false)
        } else if bytes[i] == b';' && (i == 0 || bytes[i - 1] == b'\n') {
            let start = i + 1;
            let end = text_end(bytes, start)?;
            i = end + 1;
            if i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                return Err(invalid("text delimiter suffix"));
            }
            (start, end, false)
        } else {
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            (start, i, true)
        };
        result.push(Token {
            value: &input[start..end],
            bare,
        });
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::Token;

    #[test]
    fn controls_require_bare_tokens_and_follow_cif_keyword_rules() {
        for value in [
            "_tag",
            "LOOP_",
            "sToP_",
            "GLOBAL_",
            "DATA_name",
            "SAVE_name",
        ] {
            assert!(Token { value, bare: true }.control(), "{value}");
            assert!(!Token { value, bare: false }.control(), "{value}");
        }
        for value in [
            "loop",
            "loop_extra",
            "stop_extra",
            "global_x",
            "dat",
            "sav",
            "12",
            "é",
        ] {
            assert!(!Token { value, bare: true }.control(), "{value}");
        }
    }
}
