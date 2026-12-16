//! Compound identifiers accepted by the resolver, and light normalisation of
//! free-text names.

use std::fmt;

/// What the caller is looking up.
///
/// [`Identifier::detect`] recognises CAS registry numbers, InChIKeys, InChI
/// strings and `CID:<n>`; everything else is treated as a name. SMILES is
/// never guessed (many short SMILES are also valid names, e.g. `CO`), so pass
/// [`Identifier::Smiles`] explicitly.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Identifier {
    /// A compound name in any language (English, Japanese, Chinese, Korean...).
    Name(String),
    /// A CAS registry number such as `50-78-2` (check digit validated).
    Cas(String),
    /// A standard InChIKey.
    InChIKey(String),
    /// An InChI string (`InChI=1S/...`).
    InChI(String),
    /// A SMILES string.
    Smiles(String),
    /// A PubChem compound id.
    Cid(u64),
}

impl Identifier {
    /// Classify a free-text query. Names are normalised with
    /// [`normalize_name`].
    pub fn detect(query: &str) -> Identifier {
        let q = normalize_name(query);
        if is_inchikey(&q) {
            return Identifier::InChIKey(q);
        }
        if q.starts_with("InChI=") {
            return Identifier::InChI(q);
        }
        if is_valid_cas(&q) {
            return Identifier::Cas(q);
        }
        if let Some(cid) = parse_cid(&q) {
            return Identifier::Cid(cid);
        }
        Identifier::Name(q)
    }

    /// Short machine-readable kind label (`"name"`, `"cas"`, ...).
    pub fn kind(&self) -> &'static str {
        match self {
            Identifier::Name(_) => "name",
            Identifier::Cas(_) => "cas",
            Identifier::InChIKey(_) => "inchikey",
            Identifier::InChI(_) => "inchi",
            Identifier::Smiles(_) => "smiles",
            Identifier::Cid(_) => "cid",
        }
    }

    /// Build an identifier of an explicit kind. Returns `None` for an unknown
    /// kind or a value that is not valid for it (bad CAS check digit,
    /// malformed InChIKey, non-numeric CID).
    pub fn with_kind(kind: &str, value: &str) -> Option<Identifier> {
        let v = value.trim();
        match kind {
            "auto" => Some(Identifier::detect(v)),
            "name" => Some(Identifier::Name(normalize_name(v))),
            "cas" => {
                let n = normalize_name(v);
                is_valid_cas(&n).then_some(Identifier::Cas(n))
            }
            "inchikey" => {
                let n = v.to_ascii_uppercase();
                is_inchikey(&n).then_some(Identifier::InChIKey(n))
            }
            "inchi" => v
                .starts_with("InChI=")
                .then(|| Identifier::InChI(v.to_string())),
            "smiles" => (!v.is_empty()).then(|| Identifier::Smiles(v.to_string())),
            "cid" => parse_cid(v).or_else(|| v.parse().ok()).map(Identifier::Cid),
            _ => None,
        }
    }

    /// The query text (CID rendered as a number).
    pub fn value(&self) -> String {
        match self {
            Identifier::Name(s)
            | Identifier::Cas(s)
            | Identifier::InChIKey(s)
            | Identifier::InChI(s)
            | Identifier::Smiles(s) => s.clone(),
            Identifier::Cid(c) => c.to_string(),
        }
    }
}

impl fmt::Display for Identifier {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.kind(), self.value())
    }
}

/// Normalise a typed or pasted compound name without changing its meaning:
/// trims, maps full-width ASCII (`Ａ`, `２`, `（`) to ASCII, maps Unicode
/// hyphen/minus look-alikes (U+2010–U+2015, U+2212, U+FF0D) to `-`, and
/// collapses runs of whitespace (including the ideographic space) to one
/// space. The katakana long-vowel mark `ー` is left untouched.
pub fn normalize_name(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    let mut pending_space = false;
    for c in name.chars() {
        let mapped = match c {
            '\u{3000}' => ' ',
            '\u{2010}'..='\u{2015}' | '\u{2212}' => '-',
            '\u{FF01}'..='\u{FF5E}' => char::from_u32(c as u32 - 0xFEE0).unwrap_or(c),
            _ => c,
        };
        if mapped.is_whitespace() {
            pending_space = !out.is_empty();
            continue;
        }
        if pending_space {
            out.push(' ');
            pending_space = false;
        }
        out.push(mapped);
    }
    out
}

/// `true` for a syntactically valid standard InChIKey
/// (`XXXXXXXXXXXXXX-YYYYYYYYYY-Z`).
pub fn is_inchikey(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() == 27
        && b[14] == b'-'
        && b[25] == b'-'
        && b.iter()
            .enumerate()
            .all(|(i, &c)| i == 14 || i == 25 || c.is_ascii_uppercase())
}

/// `true` for a CAS registry number with a correct check digit.
pub fn is_valid_cas(s: &str) -> bool {
    let parts: Vec<&str> = s.split('-').collect();
    if parts.len() != 3
        || !(2..=7).contains(&parts[0].len())
        || parts[1].len() != 2
        || parts[2].len() != 1
        || !parts.iter().all(|p| p.bytes().all(|c| c.is_ascii_digit()))
        || parts[0].starts_with('0')
    {
        return false;
    }
    let digits: Vec<u32> = parts[0]
        .bytes()
        .chain(parts[1].bytes())
        .map(|c| u32::from(c - b'0'))
        .collect();
    let sum: u32 = digits
        .iter()
        .rev()
        .enumerate()
        .map(|(i, d)| (i as u32 + 1) * d)
        .sum();
    sum % 10 == u32::from(parts[2].as_bytes()[0] - b'0')
}

fn parse_cid(s: &str) -> Option<u64> {
    let upper = s.to_ascii_uppercase();
    let rest = upper.strip_prefix("CID")?;
    let rest = rest.trim_start_matches([':', ' ']);
    if rest.is_empty() || !rest.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    rest.parse().ok().filter(|&c| c > 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_identifier_kinds() {
        assert_eq!(
            Identifier::detect(" 50-78-2 "),
            Identifier::Cas("50-78-2".into())
        );
        assert_eq!(
            Identifier::detect("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"),
            Identifier::InChIKey("BSYNRYMUTXBXSQ-UHFFFAOYSA-N".into())
        );
        assert_eq!(Identifier::detect("CID 2244"), Identifier::Cid(2244));
        assert_eq!(Identifier::detect("cid:2244"), Identifier::Cid(2244));
        assert!(matches!(
            Identifier::detect("InChI=1S/CH4/h1H4"),
            Identifier::InChI(_)
        ));
        assert_eq!(
            Identifier::detect("アセチルサリチル酸"),
            Identifier::Name("アセチルサリチル酸".into())
        );
        // wrong CAS check digit -> treated as a name, never as CAS
        assert_eq!(
            Identifier::detect("50-78-3"),
            Identifier::Name("50-78-3".into())
        );
        assert_eq!(Identifier::detect("CID0"), Identifier::Name("CID0".into()));
    }

    #[test]
    fn cas_check_digit() {
        for ok in ["50-78-2", "7732-18-5", "64-17-5", "7647-14-5", "1333-74-0"] {
            assert!(is_valid_cas(ok), "{ok}");
        }
        for bad in [
            "50-78-1", "5-78-2", "050-78-2", "50-7-2", "50-78", "ab-cd-e",
        ] {
            assert!(!is_valid_cas(bad), "{bad}");
        }
    }

    #[test]
    fn normalises_full_width_and_dashes() {
        assert_eq!(normalize_name("２−アミノエタノール"), "2-アミノエタノール");
        assert_eq!(
            normalize_name("　ｓｏｄｉｕｍ　　ｃｈｌｏｒｉｄｅ "),
            "sodium chloride"
        );
        assert_eq!(normalize_name("（Ｒ）‐リモネン"), "(R)-リモネン");
        // katakana long vowel mark is not a dash
        assert_eq!(
            normalize_name("ベンゼンスルホン酸ナトリウム・ー"),
            "ベンゼンスルホン酸ナトリウム・ー"
        );
    }

    #[test]
    fn explicit_kinds() {
        assert_eq!(
            Identifier::with_kind("cid", "2244"),
            Some(Identifier::Cid(2244))
        );
        assert_eq!(
            Identifier::with_kind("inchikey", "bsynrymutxbxsq-uhfffaoysa-n"),
            Some(Identifier::InChIKey("BSYNRYMUTXBXSQ-UHFFFAOYSA-N".into()))
        );
        assert_eq!(Identifier::with_kind("cas", "50-78-1"), None);
        assert_eq!(Identifier::with_kind("smiles", "  "), None);
        assert_eq!(Identifier::with_kind("bogus", "x"), None);
        assert_eq!(
            Identifier::with_kind("smiles", "CCO").map(|i| i.to_string()),
            Some("smiles:CCO".into())
        );
    }
}
