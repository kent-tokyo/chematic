//! `PreProcessor`: bring a name into the ASCII spelling the grammar reads.

use super::Error;

/// Trim, spell out Greek letters and replace other non-ASCII characters.
pub fn preprocess(name: &str) -> Result<String, Error> {
    let name = name.trim_matches(|c: char| c <= ' ');
    if name.is_empty() {
        return Err(Error::new("Input chemical name was blank!"));
    }
    normalise(&multi_character_replacements(name))
}

const DOT_ENCLOSED: &[(&str, &str)] = &[
    ("a", "alpha"),
    ("b", "beta"),
    ("g", "gamma"),
    ("d", "delta"),
    ("e", "epsilon"),
    ("l", "lambda"),
    ("x", "xi"),
    ("alpha", "alpha"),
    ("beta", "beta"),
    ("gamma", "gamma"),
    ("delta", "delta"),
    ("epsilon", "epsilon"),
    ("zeta", "zeta"),
    ("eta", "eta"),
    ("lambda", "lambda"),
    ("xi", "xi"),
    ("omega", "omega"),
    ("fwdarw", "->"),
];

const ENTITIES: &[&str] = &[
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "lambda", "xi", "omega",
];

fn superscript(c: char) -> Option<char> {
    "\u{2070}\u{b9}\u{b2}\u{b3}\u{2074}\u{2075}\u{2076}\u{2077}\u{2078}\u{2079}"
        .chars()
        .position(|s| s == c)
        .and_then(|i| char::from_digit(i as u32, 10))
}

/// Lower-cased text between `open` and the next `close` within eight characters.
fn enclosed(chars: &[char], open: usize, close: char) -> Option<String> {
    let limit = (open + 9).min(chars.len());
    let end = (open + 1..limit).find(|&j| chars[j] == close)?;
    Some(
        chars[open + 1..end]
            .iter()
            .collect::<String>()
            .to_lowercase(),
    )
}

fn follows_ignoring_case(chars: &[char], at: usize, text: &str) -> bool {
    text.chars().enumerate().all(|(i, t)| {
        chars
            .get(at + i)
            .is_some_and(|c| c.eq_ignore_ascii_case(&t))
    })
}

fn multi_character_replacements(name: &str) -> String {
    let chars: Vec<char> = name.chars().collect();
    let mut out = String::with_capacity(name.len());
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        let mut skip = 0;
        match c {
            '$' => {
                let greek = match chars.get(i + 1) {
                    Some('a') => Some("alpha"),
                    Some('b') => Some("beta"),
                    Some('g') => Some("gamma"),
                    Some('d') => Some("delta"),
                    Some('e') => Some("epsilon"),
                    Some('l') => Some("lambda"),
                    _ => None,
                };
                match greek {
                    Some(word) => {
                        out.push_str(word);
                        skip = 1;
                    }
                    None => out.push(c),
                }
            }
            '.' => {
                let found = enclosed(&chars, i, '.').and_then(|text| {
                    DOT_ENCLOSED
                        .iter()
                        .find(|e| e.0 == text)
                        .map(|e| (e.1, text.chars().count()))
                });
                match found {
                    Some((word, length)) => {
                        out.push_str(word);
                        skip = length + 1;
                    }
                    None => out.push(c),
                }
            }
            '&' => {
                let found =
                    enclosed(&chars, i, ';').and_then(|text| ENTITIES.iter().find(|&&e| e == text));
                match found {
                    Some(word) => {
                        out.push_str(word);
                        skip = word.len() + 1;
                    }
                    None => out.push(c),
                }
            }
            '<' => {
                if follows_ignoring_case(&chars, i, "<sup>") {
                    out.push('^');
                    skip = 4;
                } else if follows_ignoring_case(&chars, i, "</sup>") {
                    skip = 5;
                } else {
                    out.push(c);
                }
            }
            's' | 'S' => {
                // British spelling.
                if follows_ignoring_case(&chars, i + 1, "ulph") {
                    out.push_str("sulf");
                    skip = 4;
                } else {
                    out.push(c);
                }
            }
            _ => match superscript(c) {
                Some(digit) if i > 0 && superscript(chars[i - 1]).is_some() => out.push(digit),
                Some(digit) if i > 0 && chars[i - 1].is_numeric() => {
                    out.push('^');
                    out.push(digit);
                }
                _ => out.push(c),
            },
        }
        i += 1 + skip;
    }
    out
}

fn normalise(name: &str) -> Result<String, Error> {
    let mut out = String::with_capacity(name.len());
    let mut chars = name.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\t' | '\n' | '\u{b}' | '\u{c}' | '\r' | ' ' => {
                if !out.ends_with(' ') {
                    out.push(' ');
                }
            }
            '`' => out.push('\''),
            '"' => out.push_str("''"),
            // An em dash separates the components of an adduct.
            '\u{2014}' => {
                if chars.peek().is_some() {
                    if !out.ends_with(' ') {
                        out.push(' ');
                    }
                    out.push_str("- ");
                } else {
                    out.push('-');
                }
            }
            c if c >= '\u{80}' => {
                let text = non_ascii(c)
                    .ok_or_else(|| Error::new(format!("Unrecognised unicode character: {c}")))?;
                let start = usize::from(text.starts_with(' ') && out.ends_with(' '));
                out.push_str(&text[start..]);
            }
            c if c > '\u{1f}' => out.push(c),
            _ => {}
        }
    }
    Ok(out)
}

/// The ASCII spelling of a non-ASCII character.
fn non_ascii(c: char) -> Option<&'static str> {
    Some(match c {
        '\u{3b1}' => "alpha",
        '\u{3b2}' => "beta",
        '\u{3b3}' => "gamma",
        '\u{3b4}' => "delta",
        '\u{3b5}' => "epsilon",
        '\u{3b6}' => "zeta",
        '\u{3b7}' => "eta",
        '\u{3b8}' => "theta",
        '\u{3b9}' => "iota",
        '\u{3ba}' => "kappa",
        '\u{3bb}' => "lambda",
        '\u{3bc}' => "mu",
        '\u{3bd}' => "nu",
        '\u{3be}' => "xi",
        '\u{3bf}' => "omicron",
        '\u{3c0}' => "pi",
        '\u{3c1}' => "rho",
        '\u{3c2}' => "stigma",
        '\u{3c3}' => "sigma",
        '\u{3c4}' => "tau",
        '\u{3c5}' => "upsilon",
        '\u{3c6}' => "phi",
        '\u{3c7}' => "chi",
        '\u{3c8}' => "psi",
        '\u{3c9}' => "omega",
        '\u{1d05}' => "D",
        '\u{29f}' => "L",
        '\u{b1}' => "+-",
        '\u{2213}' => "-+",
        '\u{2192}' | '\u{2794}' | '\u{2799}' | '\u{279c}' => "->",
        '\u{c6}' => "AE",
        '\u{e6}' => "ae",
        '\u{152}' => "OE",
        '\u{153}' => "oe",
        '\u{132}' => "IJ",
        '\u{133}' => "ij",
        '\u{1d6b}' => "ue",
        '\u{fb00}' => "ff",
        '\u{fb01}' => "fi",
        '\u{fb02}' => "fl",
        '\u{fb03}' => "ffi",
        '\u{fb04}' => "ffl",
        '\u{fb06}' => "st",
        '\u{e0}' => "a",
        '\u{c0}' => "A",
        '\u{e1}' => "a",
        '\u{c1}' => "A",
        '\u{e2}' => "a",
        '\u{c2}' => "A",
        '\u{e3}' => "a",
        '\u{c3}' => "A",
        '\u{e4}' => "a",
        '\u{c4}' => "A",
        '\u{e5}' => "a",
        '\u{c5}' => "A",
        '\u{e7}' => "c",
        '\u{c7}' => "C",
        '\u{e8}' => "e",
        '\u{c8}' => "E",
        '\u{e9}' => "e",
        '\u{c9}' => "E",
        '\u{ea}' => "e",
        '\u{ca}' => "E",
        '\u{eb}' => "e",
        '\u{cb}' => "E",
        '\u{ec}' => "i",
        '\u{cc}' => "I",
        '\u{ed}' => "i",
        '\u{cd}' => "I",
        '\u{ee}' => "i",
        '\u{ce}' => "I",
        '\u{ef}' => "i",
        '\u{cf}' => "I",
        '\u{f2}' => "o",
        '\u{d2}' => "O",
        '\u{f3}' => "o",
        '\u{d3}' => "O",
        '\u{f4}' => "o",
        _ => return other_non_ascii(c),
    })
}

fn other_non_ascii(c: char) -> Option<&'static str> {
    Some(match c {
        '\u{d4}' => "O",
        '\u{f5}' => "o",
        '\u{d5}' => "O",
        '\u{f6}' => "o",
        '\u{d6}' => "O",
        '\u{f9}' => "u",
        '\u{d9}' => "U",
        '\u{fa}' => "u",
        '\u{da}' => "U",
        '\u{fb}' => "u",
        '\u{db}' => "U",
        '\u{fc}' => "u",
        '\u{dc}' => "U",
        '\u{fd}' => "y",
        '\u{dd}' => "Y",
        '\u{115}' => "e",
        '\u{114}' => "E",
        '\u{117}' => "e",
        '\u{116}' => "E",
        '\u{2070}' => "0",
        '\u{b9}' => "1",
        '\u{b2}' => "2",
        '\u{b3}' => "3",
        '\u{2074}' => "4",
        '\u{2075}' => "5",
        '\u{2076}' => "6",
        '\u{2077}' => "7",
        '\u{2078}' => "8",
        '\u{2079}' => "9",
        '\u{2080}' => "0",
        '\u{2081}' => "1",
        '\u{2082}' => "2",
        '\u{2083}' => "3",
        '\u{2084}' => "4",
        '\u{2085}' => "5",
        '\u{2086}' => "6",
        '\u{2087}' => "7",
        '\u{2088}' => "8",
        '\u{2089}' => "9",
        '\u{2018}' => "'",
        '\u{2019}' => "'",
        '\u{201b}' => "'",
        '\u{2bc}' => "'",
        '\u{201c}' => "''",
        '\u{201d}' => "''",
        '\u{2032}' => "'",
        '\u{2033}' => "''",
        '\u{2034}' => "'''",
        '\u{2057}' => "''''",
        '\u{2b9}' => "'",
        '\u{2ba}' => "''",
        '\u{2035}' => "'",
        '\u{2036}' => "''",
        '\u{2037}' => "'''",
        '\u{b4}' => "'",
        '\u{2ca}' => "'",
        '\u{301}' => "'",
        '\u{2dd}' => "''",
        '\u{30b}' => "''",
        '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2014}' | '\u{2015}'
        | '\u{2212}' => "-",
        '\u{2dc}' | '\u{223c}' | '\u{301c}' => "~",
        '\u{ff0c}' => ",",
        '\u{ff1a}' => ":",
        '\u{ff1b}' => ";",
        '\u{ff08}' => "(",
        '\u{ff09}' => ")",
        '\u{ff3b}' => "[",
        '\u{ff3d}' => "]",
        '\u{3010}' => "[",
        '\u{3011}' => "]",
        '\u{ff5b}' => "{",
        '\u{ff5d}' => "}",
        '\u{df}' => "beta",
        '\u{2000}' | '\u{2001}' | '\u{2002}' | '\u{2003}' | '\u{2004}' | '\u{2005}'
        | '\u{2006}' | '\u{2008}' | '\u{2009}' | '\u{200a}' | '\u{205f}' | '\u{a0}'
        | '\u{2007}' | '\u{202f}' | '\u{3000}' => " ",
        '\u{ad}' | '\u{200b}' | '\u{200d}' | '\u{feff}' => "",
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spellings_are_brought_to_ascii() {
        for (name, expected) in [
            ("$a-d-glucose", "alpha-d-glucose"),
            ("$b$g$d$e$l$q", "betagammadeltaepsilonlambda$q"),
            (".alpha.-.fwdarw..q.", "alpha-->.q."),
            ("&beta;-&nope;", "beta-&nope;"),
            ("1<sup>5</SUP><b>", "1^5<b>"),
            ("Sulphur sulfur", "sulfur sulfur"),
            ("2\u{b9}\u{b2} a\u{b2}", "2^12 a2"),
            ("a \t\n b`\"", "a b'''"),
            ("a\u{2014}b\u{2014}", "a - b-"),
            ("a\u{1}b", "ab"),
        ] {
            assert_eq!(preprocess(name).unwrap(), expected, "{name:?}");
        }
        assert!(preprocess("  ").is_err());
        assert!(preprocess("\u{4e00}").is_err());
    }

    #[test]
    fn every_known_character_has_an_ascii_spelling() {
        let known: Vec<&str> = (0x80..=0xffff_u32)
            .filter_map(char::from_u32)
            .filter_map(non_ascii)
            .collect();
        assert!(known.len() > 80, "{}", known.len());
        assert!(known.iter().all(|text| text.is_ascii()));
    }
}
