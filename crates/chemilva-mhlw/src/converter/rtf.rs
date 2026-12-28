//! Text of an RTF document.
//!
//! Reads paragraphs, tabs, table cells and rows, `\'hh` bytes in the code page
//! of `\ansicpg`, and `\u` characters. Font tables, pictures, headers, footers
//! and other destinations are skipped. Per-font character sets are not read.

use encoding_rs::Encoding;

/// Destinations whose content is not document text.
const SKIPPED: &[&str] = &[
    "colortbl",
    "datastore",
    "fldinst",
    "fonttbl",
    "footer",
    "footerf",
    "footerl",
    "footerr",
    "generator",
    "header",
    "headerf",
    "headerl",
    "headerr",
    "info",
    "latentstyles",
    "listoverridetable",
    "listtable",
    "object",
    "pict",
    "revtbl",
    "rsidtbl",
    "stylesheet",
    "themedata",
    "xmlnstbl",
];

#[derive(Clone, Copy)]
struct Group {
    skipped: bool,
    /// Number of fallback characters that follow each `\u`.
    fallback: usize,
}

struct Reader<'a> {
    input: &'a [u8],
    at: usize,
    groups: Vec<Group>,
    group: Group,
    code_page: &'static Encoding,
    bytes: Vec<u8>,
    units: Vec<u16>,
    to_skip: usize,
    out: String,
}

pub(crate) fn text(input: &[u8]) -> Option<String> {
    if !input.starts_with(b"{\\rtf") {
        return None;
    }
    let mut reader = Reader {
        input,
        at: 0,
        groups: Vec::new(),
        group: Group {
            skipped: false,
            fallback: 1,
        },
        code_page: encoding_rs::WINDOWS_1252,
        bytes: Vec::new(),
        units: Vec::new(),
        to_skip: 0,
        out: String::new(),
    };
    reader.run();
    Some(reader.out)
}

fn code_page(number: i32) -> Option<&'static Encoding> {
    match number {
        932 => Some(encoding_rs::SHIFT_JIS),
        936 => Some(encoding_rs::GBK),
        949 => Some(encoding_rs::EUC_KR),
        950 => Some(encoding_rs::BIG5),
        874 | 1250..=1258 => Encoding::for_label(format!("windows-{number}").as_bytes()),
        65001 => Some(encoding_rs::UTF_8),
        _ => None,
    }
}

impl Reader<'_> {
    fn next(&mut self) -> Option<u8> {
        let byte = self.input.get(self.at).copied();
        self.at += 1;
        byte
    }

    fn peek(&self) -> Option<u8> {
        self.input.get(self.at).copied()
    }

    fn run(&mut self) {
        while let Some(byte) = self.next() {
            match byte {
                b'{' => {
                    self.to_skip = 0;
                    self.groups.push(self.group);
                }
                b'}' => {
                    self.to_skip = 0;
                    self.group = self.groups.pop().unwrap_or(self.group);
                }
                b'\\' => self.control(),
                b'\r' | b'\n' => {}
                _ => self.byte(byte),
            }
        }
        self.flush();
    }

    fn flush_bytes(&mut self) {
        if !self.bytes.is_empty() {
            let (text, _) = self.code_page.decode_without_bom_handling(&self.bytes);
            self.out.push_str(&text);
            self.bytes.clear();
        }
    }

    fn flush_units(&mut self) {
        if !self.units.is_empty() {
            self.out.push_str(&String::from_utf16_lossy(&self.units));
            self.units.clear();
        }
    }

    fn flush(&mut self) {
        self.flush_bytes();
        self.flush_units();
    }

    /// One byte of text in the document code page.
    fn byte(&mut self, byte: u8) {
        if self.to_skip > 0 {
            self.to_skip -= 1;
        } else if !self.group.skipped {
            self.flush_units();
            self.bytes.push(byte);
        }
    }

    fn character(&mut self, c: char) {
        if !self.group.skipped {
            self.flush();
            self.out.push(c);
        }
    }

    fn control(&mut self) {
        let Some(first) = self.next() else { return };
        if first.is_ascii_alphabetic() {
            self.at -= 1;
            let (word, parameter) = self.word();
            return self.word_effect(&word, parameter);
        }
        match first {
            b'\'' => {
                let hex = self.input.get(self.at..self.at + 2);
                let value = hex
                    .and_then(|h| std::str::from_utf8(h).ok())
                    .and_then(|h| u8::from_str_radix(h, 16).ok());
                self.at += 2;
                if let Some(value) = value {
                    self.byte(value);
                }
            }
            b'\\' | b'{' | b'}' => self.byte(first),
            b'~' => self.character(' '),
            b'_' => self.character('-'),
            b'*' => self.group.skipped = true,
            b'\r' | b'\n' => self.character('\n'),
            _ => {}
        }
    }

    /// A control word, its numeric parameter and the space that ends it.
    fn word(&mut self) -> (String, Option<i32>) {
        let mut word = String::new();
        while let Some(c) = self.peek().filter(u8::is_ascii_alphabetic) {
            word.push(char::from(c));
            self.at += 1;
        }
        let mut digits = String::new();
        if self.peek() == Some(b'-') {
            digits.push('-');
            self.at += 1;
        }
        while let Some(c) = self.peek().filter(u8::is_ascii_digit) {
            digits.push(char::from(c));
            self.at += 1;
        }
        if self.peek() == Some(b' ') {
            self.at += 1;
        }
        (word, digits.parse().ok())
    }

    fn word_effect(&mut self, word: &str, parameter: Option<i32>) {
        if SKIPPED.contains(&word) {
            self.group.skipped = true;
            return;
        }
        match (word, parameter) {
            ("ansicpg", Some(n)) => {
                self.code_page = code_page(n).unwrap_or(self.code_page);
            }
            ("uc", Some(n)) => self.group.fallback = usize::try_from(n).unwrap_or(0),
            ("u", Some(n)) => {
                if !self.group.skipped {
                    self.flush_bytes();
                    // Negative values are the upper half of the UTF-16 range.
                    self.units.push(n as u16);
                }
                self.to_skip = self.group.fallback;
            }
            ("bin", Some(n)) => {
                self.at = self.at.saturating_add(usize::try_from(n).unwrap_or(0));
            }
            ("par" | "line" | "row" | "nestrow" | "sect" | "page", _) => self.character('\n'),
            ("tab" | "cell" | "nestcell", _) => self.character('\t'),
            ("emdash", _) => self.character('—'),
            ("endash", _) => self.character('–'),
            ("bullet", _) => self.character('•'),
            ("lquote", _) => self.character('‘'),
            ("rquote", _) => self.character('’'),
            ("ldblquote", _) => self.character('“'),
            ("rdblquote", _) => self.character('”'),
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paragraphs_cells_and_skipped_destinations() {
        let rtf = br"{\rtf1\ansi{\fonttbl{\f0 Arial;}}{\*\unknown hidden}{\header head\par}Title\par\trowd a\cell b\cell\row\{x\}\par}";
        assert_eq!(text(rtf).unwrap(), "Title\na\tb\t\n{x}\n");
    }

    #[test]
    fn code_page_bytes_and_unicode_escapes() {
        // Shift_JIS 製品, then U+540D with a one byte fallback, then a surrogate pair.
        let rtf = br"{\rtf1\ansi\ansicpg932 \'90\'bb\'95\'69\u21517?\uc0\u-10174\u-8265 }";
        assert_eq!(text(rtf).unwrap(), "製品名\u{20BB7}");
    }

    #[test]
    fn not_rtf() {
        assert_eq!(text(b"plain"), None);
    }
}
