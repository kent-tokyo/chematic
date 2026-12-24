//! `CASTools.uninvertCASName`: `Acetic acid, 2-chloro-` to
//! `2-Chloroacetic acid`.

use std::sync::OnceLock;

use regex_lite::Regex;

use super::Error;
use super::words::{
    Reading, WordType, compound_with_phrase, get_parses, is_collective_index, split_into_words,
};

struct Patterns {
    functional_allowing_prefix: Regex,
    starts_with_three_letters: Regex,
    /// Descriptors that keep their hyphen before the parent.
    descriptor: Regex,
    /// Greek names that keep it unless a letter follows.
    greek: Regex,
}

fn patterns() -> &'static Patterns {
    static PATTERNS: OnceLock<Patterns> = OnceLock::new();
    PATTERNS.get_or_init(|| {
        let new = |p: &str| Regex::new(p).expect("constant pattern");
        Patterns {
            functional_allowing_prefix: new(
                r"(?i)^(?:((((1-)?(anilin|azetidin|piperazin|piperidin|pyrrolidin)|(4-)?morpholin)e?[ \-]?)?amid|anilid|azetidid|hydrazid|(thi|selen|tellur)?oxim|hydrazon|(iso)?(semicarbazon|thiosemicarbazon|selenosemicarbazon|tellurosemicarbazon)|imid|imin|morpholid|piperazid|piperidid|pyrrolidid|semioxamazon)e?[\]\)\}]*)$",
            ),
            starts_with_three_letters: new("^[A-Za-z]{3}"),
            descriptor: new(
                r"(?i)^(?:glycero|erythro|threo|ribo|arabino|xylo|lyxo|allo|altro|gluco|manno|gulo|ido|galacto|talo|chiro|epi|muco|myo|neo|scyllo|meso|cis|trans|endo|exo|syn|anti|rel|rac\.?|racem\.?|racemic|all-(?:cis|trans)|apio|ortho|meta|para|sym|asym|uns|unsym|vic|sec\.?|secondary|tert\.?|tertiary|normal|aci|active|half)-",
            ),
            greek: new(
                r"(?i)^(?:alpha|beta|gamma|delta|epsilon|zeta|eta|theta|iota|kappa|lambda|mu|nu|xi|omicron|pi|rho|sigma|tau|upsilon|phi|chi|psi|omega)[^A-Za-z]",
            ),
        }
    })
}

/// Java's `String.split`: trailing empty pieces are dropped.
fn split<'a>(text: &'a str, separator: &str) -> Vec<&'a str> {
    let mut parts: Vec<&str> = text.split(separator).collect();
    while parts.len() > 1 && parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}

fn ends_with(text: &str, suffix: &str) -> bool {
    text.len() >= suffix.len()
        && text.as_bytes()[text.len() - suffix.len()..].eq_ignore_ascii_case(suffix.as_bytes())
}

fn is_acid(text: &str) -> bool {
    let trimmed = text.trim_end_matches([']', ')', '}']);
    trimmed.eq_ignore_ascii_case("acid")
}

fn missing_close_bracket(component: &str) -> Option<char> {
    let mut level = 0i32;
    let mut open = None;
    for c in component.chars() {
        match c {
            '(' | '[' | '{' => {
                level += 1;
                if level == 1 {
                    open = Some(c);
                }
            }
            ')' | ']' | '}' => {
                level -= 1;
                if level < 0 {
                    return None;
                }
            }
            _ => {}
        }
    }
    match (level, open) {
        (1, Some('(')) => Some(')'),
        (1, Some('[')) => Some(']'),
        (1, Some('{')) => Some('}'),
        _ => None,
    }
}

/// `ic acid` to `ate`, `ous acid` to `ite`, for an ester of the parent.
fn uninvert_ester(parent: &str) -> Result<String, Error> {
    let failed = || Error::new("Failed to uninvert CAS ester");
    let (body, close) = match parent.strip_suffix(')') {
        Some(body) => (body, ")"),
        None => (parent, ""),
    };
    let (cut, ending) = if ends_with(body, "ic acid") {
        (7, "ate")
    } else if ends_with(body, "ous acid") {
        (8, "ite")
    } else if ends_with(body, "ine") {
        (1, "ate")
    } else {
        return Err(failed());
    };
    Ok(format!("{}{ending}{close}", &body[..body.len() - cut]))
}

/// The type of a word, preferring a functional term over a full word.
fn agreed_type(readings: &[Reading], component: &str) -> Result<WordType, Error> {
    let mut found = readings
        .first()
        .ok_or_else(|| Error::new("No reading"))?
        .word_type()?;
    for reading in &readings[1..] {
        let other = reading.word_type()?;
        if found != other {
            match (found, other) {
                (WordType::FunctionalTerm, WordType::Full)
                | (WordType::Full, WordType::FunctionalTerm) => found = WordType::FunctionalTerm,
                _ => {
                    return Err(Error::new(format!(
                        "{component} can be interpreted in multiple ways in a CAS name"
                    )));
                }
            }
        }
    }
    Ok(found)
}

#[derive(Default)]
struct Parts {
    parent: String,
    substituents: Vec<String>,
    separate_substituents: Vec<String>,
    functional_terms: Vec<String>,
    added_bracket: bool,
    ester: bool,
}

impl Parts {
    /// A word of the inverted part that is not a hyphenated prefix.
    fn word(&mut self, components: &[&str], c: &mut usize) -> Result<(), Error> {
        let component = components[*c];
        let result = get_parses(component)?;
        let mut words = if result.readings.is_empty() {
            Vec::new()
        } else {
            split_into_words(result.readings, component)
        };
        if words.is_empty() {
            if is_collective_index(component) {
                return Ok(());
            }
            return Err(Error::new(format!(
                "Unable to interpret: {component} (as part of a CAS index name)"
            )));
        }
        let kind = agreed_type(&words[0].readings, component)?;
        let unrecognised = || Error::new("Unrecognised CAS index name form");
        if words.len() == 2 && kind == WordType::Substituent {
            // For example `O-methyloxime`, read as `O-methyl` and `oxime`.
            let second = words.pop().ok_or_else(unrecognised)?;
            if agreed_type(&second.readings, component)? == WordType::FunctionalTerm
                && patterns().functional_allowing_prefix.is_match(&second.text)
            {
                self.functional_terms.push(component.to_string());
                return Ok(());
            }
            return Err(unrecognised());
        }
        if words.len() != 1 {
            return Err(unrecognised());
        }
        match kind {
            WordType::FunctionalTerm => {
                if component.eq_ignore_ascii_case("ester") {
                    if self.separate_substituents.is_empty() {
                        return Err(Error::new("ester without substituents in a CAS name"));
                    }
                    if self.ester {
                        return Err(Error::new("ester mentioned more than once in a CAS name"));
                    }
                    self.parent = uninvert_ester(&self.parent)?;
                    self.ester = true;
                } else {
                    self.functional_terms.push(component.to_string());
                }
            }
            WordType::Substituent => self.separate_substituents.push(component.to_string()),
            WordType::Full => {
                const SALT_ENDINGS: [&str; 7] = [
                    "ate",
                    "ite",
                    "ium",
                    "hydrofluoride",
                    "hydrochloride",
                    "hydrobromide",
                    "hydroiodide",
                ];
                if SALT_ENDINGS.iter().any(|s| ends_with(component, s)) {
                    self.functional_terms.push(component.to_string());
                } else if ends_with(component, "ic")
                    && components
                        .get(*c + 1)
                        .is_some_and(|next| next.eq_ignore_ascii_case("acid"))
                {
                    self.functional_terms.push(component.to_string());
                    *c += 1;
                    self.functional_terms.push(components[*c].to_string());
                } else {
                    return Err(Error::new(format!(
                        "Unable to interpret: {component} (as part of a CAS index name)"
                    )));
                }
            }
        }
        Ok(())
    }
}

pub(crate) fn uninvert(name: &str) -> Result<String, Error> {
    let pieces = split(name, ", ");
    let mut parts = Parts {
        parent: pieces[0].to_string(),
        ..Parts::default()
    };
    let mut parent_words: Vec<String> = split(&parts.parent, " ")
        .iter()
        .map(|w| w.to_string())
        .collect();
    if parent_words.len() != 1 {
        if parent_words.last().is_some_and(|w| is_collective_index(w)) {
            parts.parent = parent_words[..parent_words.len() - 1].concat();
            parent_words = split(&parts.parent, " ")
                .iter()
                .map(|w| w.to_string())
                .collect();
        }
        for word in parent_words.iter().skip(1) {
            if !is_acid(word) && get_parses(word)?.readings.is_empty() {
                return Err(Error::new(
                    "Invalid CAS name. Parent compound was followed by an unexpected term",
                ));
            }
        }
    }
    for piece in &pieces[1..] {
        let compound_with = compound_with_phrase(piece).is_some();
        let components = split(piece, " ");
        let mut c = 0;
        while c < components.len() {
            let component = components[c];
            if compound_with {
                parts.functional_terms.push(component.to_string());
            } else if component.ends_with('-') {
                if let Some(bracket) = missing_close_bracket(component) {
                    if parts.added_bracket {
                        return Err(Error::new("Close bracket appears to be missing"));
                    }
                    parts.parent.push(bracket);
                    parts.added_bracket = true;
                }
                parts.substituents.push(component.to_string());
            } else {
                parts.word(&components, &mut c)?;
            }
            c += 1;
        }
    }
    let mut out = String::new();
    for term in &parts.separate_substituents {
        out.push_str(term);
        out.push(' ');
    }
    // In older CAS names a stereochemistry term follows the substituent it
    // applies to, so the prefixes are written in reverse order.
    for substituent in parts.substituents.iter().rev() {
        out.push_str(substituent);
    }
    let p = patterns();
    if out.ends_with('-')
        && p.starts_with_three_letters.is_match(&parts.parent)
        && !p.descriptor.is_match(&parts.parent)
        && !p.greek.is_match(&parts.parent)
    {
        out.pop();
    }
    out.push_str(&parts.parent);
    for term in &parts.functional_terms {
        out.push(' ');
        out.push_str(term);
    }
    Ok(out)
}
