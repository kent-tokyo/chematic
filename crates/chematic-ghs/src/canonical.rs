//! Language-independent reading of published GHS endpoint names and category
//! strings. The source wording stays authoritative: anything not recognised is
//! reported as undetermined, never as equal or as "not classified".

use crate::ClassificationState;
use std::collections::BTreeSet;

/// One category token with the qualifier published next to it, if any.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub struct Category {
    pub token: String,
    pub qualifier: String,
}

/// Comparable form of one published classification string.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Canonical {
    pub state: ClassificationState,
    pub categories: BTreeSet<Category>,
}

/// Result of comparing two published classification strings.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Comparison {
    /// Same state, categories and qualifiers.
    Equivalent,
    /// A different state or category set.
    Different,
    /// Same categories, different qualifiers or target organs.
    QualifierDiffers,
    /// The wording cannot be compared reliably.
    Undetermined,
}

/// Fold full-width ASCII and drop all whitespace.
fn fold(text: &str) -> String {
    text.chars()
        .map(|c| match c {
            '\u{FF01}'..='\u{FF5E}' => char::from_u32(c as u32 - 0xFEE0).unwrap_or(c),
            '\u{2010}'..='\u{2015}' | '\u{2212}' => '-',
            _ => c,
        })
        .filter(|c| !c.is_whitespace())
        .flat_map(char::to_lowercase)
        .collect()
}

fn endpoint_form(text: &str) -> String {
    fold(text).chars().filter(|c| c.is_alphanumeric()).collect()
}

/// Stable key of a GHS hazard endpoint written in Japanese, English, Chinese or
/// Korean. Unknown wording returns `None`; no fuzzy matching occurs.
pub fn endpoint_key(name: &str) -> Option<&'static str> {
    let wanted = endpoint_form(name);
    crate::endpoints::ENDPOINTS
        .iter()
        .find(|(_, names)| names.iter().any(|n| endpoint_form(n) == wanted))
        .map(|(key, _)| *key)
}

const WHOLE: [(&str, ClassificationState); 17] = [
    ("", ClassificationState::NotProvided),
    ("-", ClassificationState::NotProvided),
    ("分類できない", ClassificationState::InsufficientData),
    (
        "classificationnotpossible",
        ClassificationState::InsufficientData,
    ),
    ("无法分类", ClassificationState::InsufficientData),
    ("분류불가", ClassificationState::InsufficientData),
    (
        "区分に該当しない(分類対象外)",
        ClassificationState::OutOfScope,
    ),
    ("分類対象外", ClassificationState::OutOfScope),
    ("notapplicable", ClassificationState::OutOfScope),
    ("不适用", ClassificationState::OutOfScope),
    ("해당없음", ClassificationState::OutOfScope),
    ("区分に該当しない", ClassificationState::NotClassified),
    ("区分外", ClassificationState::NotClassified),
    ("notclassified", ClassificationState::NotClassified),
    ("不分类", ClassificationState::NotClassified),
    ("不分類", ClassificationState::NotClassified),
    ("분류되지않음", ClassificationState::NotClassified),
];

/// Longest first, so that `category` wins over `cat`.
const PREFIXES: [&str; 8] = [
    "category", "division", "cat.", "type", "区分", "类别", "類別", "구분",
];
const MORE_PREFIXES: [&str; 4] = ["タイプ", "等級", "类型", "cat"];
const SEPARATORS: [char; 8] = [',', '、', ';', '/', '・', '+', '&', '及'];

fn category_token(rest: &str) -> Option<(String, &str)> {
    let prefix = PREFIXES
        .iter()
        .chain(MORE_PREFIXES.iter())
        .find(|p| rest.starts_with(**p))?;
    let after = &rest[prefix.len()..];
    let mut chars = after.char_indices();
    let (_, first) = chars.next()?;
    let type_like = matches!(*prefix, "type" | "タイプ" | "类型");
    if type_like {
        return matches!(first, 'a'..='g')
            .then(|| (format!("type {}", first.to_ascii_uppercase()), &after[1..]));
    }
    if !matches!(first, '1'..='5') {
        return None;
    }
    let mut end = 1;
    let bytes = after.as_bytes();
    if bytes.get(1) == Some(&b'.') && bytes.get(2).is_some_and(u8::is_ascii_digit) {
        end = 3;
    } else if bytes.get(1).is_some_and(|b| matches!(b, b'a'..=b'c')) {
        end = 2;
    }
    if after[end..].starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    Some((after[..end].to_ascii_uppercase(), &after[end..]))
}

/// Split a leading parenthesised qualifier, allowing nesting.
fn qualifier(rest: &str) -> Option<(String, &str)> {
    if !rest.starts_with('(') {
        return Some((String::new(), rest));
    }
    let mut depth = 0usize;
    for (i, c) in rest.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some((rest[1..i].into(), &rest[i + 1..]));
                }
            }
            _ => {}
        }
    }
    None
}

fn categories(text: &str) -> Option<BTreeSet<Category>> {
    let mut rest = text;
    let mut found = BTreeSet::new();
    while !rest.is_empty() {
        let (token, after) = category_token(rest)?;
        let (qualifier, after) = qualifier(after)?;
        found.insert(Category { token, qualifier });
        rest = after.trim_start_matches(SEPARATORS);
    }
    (!found.is_empty()).then_some(found)
}

/// Read a published classification string. Wording that is not fully understood
/// is `Unrecognized` with no categories.
pub fn canonical(raw: &str) -> Canonical {
    let text = fold(raw);
    let whole = WHOLE.iter().find(|(word, _)| *word == text);
    let (state, categories) = match whole {
        Some(&(_, state)) => (state, BTreeSet::new()),
        None => match categories(&text) {
            Some(found) => (ClassificationState::Classified, found),
            None => (ClassificationState::Unrecognized, BTreeSet::new()),
        },
    };
    Canonical { state, categories }
}

#[derive(PartialEq, Eq)]
enum Script {
    None,
    Latin,
    Hangul,
    Cjk,
}

fn script(categories: &BTreeSet<Category>) -> Script {
    let mut found = Script::None;
    for c in categories.iter().flat_map(|c| c.qualifier.chars()) {
        match c {
            '\u{AC00}'..='\u{D7A3}' => return Script::Hangul,
            '\u{3040}'..='\u{30FF}' | '\u{4E00}'..='\u{9FFF}' => found = Script::Cjk,
            c if c.is_ascii_alphabetic() && found == Script::None => found = Script::Latin,
            _ => {}
        }
    }
    found
}

/// Compare two published classification strings for one endpoint.
pub fn compare(a: &str, b: &str) -> Comparison {
    if fold(a) == fold(b) {
        return Comparison::Equivalent;
    }
    let (a, b) = (canonical(a), canonical(b));
    let unknown = ClassificationState::Unrecognized;
    if a.state == unknown || b.state == unknown {
        return Comparison::Undetermined;
    }
    let tokens = |c: &Canonical| -> BTreeSet<String> {
        c.categories.iter().map(|c| c.token.clone()).collect()
    };
    if a.state != b.state || tokens(&a) != tokens(&b) {
        return Comparison::Different;
    }
    if a.categories == b.categories {
        return Comparison::Equivalent;
    }
    let (left, right) = (script(&a.categories), script(&b.categories));
    if left != right && left != Script::None && right != Script::None {
        Comparison::Undetermined
    } else {
        Comparison::QualifierDiffers
    }
}
