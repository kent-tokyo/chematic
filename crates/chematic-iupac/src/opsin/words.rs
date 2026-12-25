//! `Tokeniser` and `WordTools`: split a name into words and each word into
//! tokens.

use super::Error;
use super::lexicon::lexicon;
use super::tokenise;

/// Grammar symbols that end a substituent, a main group and a functional term.
const END_OF_SUBSTITUENT: char = '\u{e9}';
const END_OF_MAINGROUP: char = '\u{e2}';
const END_OF_FUNCTIONALTERM: char = '\u{fb}';

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WordType {
    Full,
    Substituent,
    FunctionalTerm,
}

impl WordType {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            WordType::Full => "full",
            WordType::Substituent => "substituent",
            WordType::FunctionalTerm => "functionalTerm",
        }
    }
}

/// One way to read a word.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Reading {
    pub tokens: Vec<String>,
    pub symbols: Vec<u16>,
}

impl Reading {
    fn annotation(&self, i: usize) -> char {
        lexicon().symbols[usize::from(self.symbols[i])].code
    }

    fn ends_chunk(&self, i: usize) -> bool {
        matches!(
            self.annotation(i),
            END_OF_SUBSTITUENT | END_OF_MAINGROUP | END_OF_FUNCTIONALTERM
        )
    }

    /// Token ranges of the substituents, main group and functional term.
    /// Tokens after the last end symbol belong to no range.
    pub(crate) fn chunks(&self) -> Vec<std::ops::Range<usize>> {
        let mut chunks = Vec::new();
        let mut start = 0;
        for i in 0..self.tokens.len() {
            if self.ends_chunk(i) {
                chunks.push(start..i + 1);
                start = i + 1;
            }
        }
        chunks
    }

    pub(crate) fn word_type(&self) -> Result<WordType, Error> {
        match self.tokens.len().checked_sub(1).map(|i| self.annotation(i)) {
            Some(END_OF_MAINGROUP) => Ok(WordType::Full),
            Some(END_OF_SUBSTITUENT) => Ok(WordType::Substituent),
            Some(END_OF_FUNCTIONALTERM) => Ok(WordType::FunctionalTerm),
            _ => Err(Error::new("Unable to determine word type")),
        }
    }

    fn text(&self) -> String {
        self.tokens.concat()
    }

    fn slice(&self, range: std::ops::Range<usize>) -> Reading {
        Reading {
            tokens: self.tokens[range.clone()].to_vec(),
            symbols: self.symbols[range].to_vec(),
        }
    }

    /// The words of a reading whose spaces were left out, as in
    /// `ethylchloride`; `None` when it is a single word.
    fn split_omitted_spaces(&self) -> Option<(Vec<Reading>, usize)> {
        let chunks = self.chunks();
        let functional = |c: &std::ops::Range<usize>| {
            c.clone()
                .any(|i| self.annotation(i) == END_OF_FUNCTIONALTERM)
        };
        if chunks.len() <= 1 || !chunks.iter().any(functional) {
            return None;
        }
        let mut words = Vec::new();
        let mut functional_length = 0;
        let (mut start, mut end) = (0, 0);
        for chunk in &chunks {
            let last = self.annotation(chunk.end - 1);
            if last == END_OF_FUNCTIONALTERM && end > start {
                words.push(self.slice(start..end));
                start = end;
            }
            end = chunk.end;
            if last == END_OF_FUNCTIONALTERM || last == END_OF_MAINGROUP || end == self.tokens.len()
            {
                let word = self.slice(start..end);
                if last == END_OF_FUNCTIONALTERM {
                    functional_length = word.text().len();
                }
                words.push(word);
                start = end;
            }
        }
        Some((words, functional_length))
    }
}

/// A word and its readings.
#[derive(Debug, Clone)]
pub(crate) struct Word {
    pub text: String,
    pub readings: Vec<Reading>,
    /// An explicit mixture delimiter follows the word.
    pub ends_component: bool,
}

pub(crate) struct ParseResult<'a> {
    pub readings: Vec<Reading>,
    /// What no reading covers (the whole word when there is none).
    pub uninterpretable: &'a str,
}

/// `ParseRules.getParses`.
pub(crate) fn get_parses(word: &str) -> Result<ParseResult<'_>, Error> {
    let lower = word.to_ascii_lowercase();
    let found = tokenise::parses(word, &lower)
        .map_err(|_| Error::new("Too many readings of a word in the grammar"))?;
    let readings: Vec<Reading> = found
        .parses
        .iter()
        .map(|p| Reading {
            tokens: p.tokens.iter().map(|t| t.to_string()).collect(),
            symbols: p.symbols.clone(),
        })
        .collect();
    let uninterpretable = if readings.is_empty() {
        word
    } else {
        &word[found.parsed..]
    };
    Ok(ParseResult {
        readings,
        uninterpretable,
    })
}

/// `WordTools.splitIntoParseWords`.
pub(crate) fn split_into_words(readings: Vec<Reading>, text: &str) -> Vec<Word> {
    let mut well_formed = Vec::new();
    let mut split: Vec<Vec<Reading>> = Vec::new();
    let mut fewest_words = usize::MAX;
    let mut longest_functional = 0;
    for reading in readings {
        let Some((words, functional)) = reading.split_omitted_spaces() else {
            well_formed.push(reading);
            continue;
        };
        if words.len() > fewest_words {
            continue;
        }
        if words.len() < fewest_words {
            split.clear();
            fewest_words = words.len();
            longest_functional = 0;
        }
        if functional >= longest_functional {
            if functional > longest_functional {
                split.clear();
                longest_functional = functional;
            }
            split.push(words);
        }
    }
    let word = |text: String, readings| Word {
        text,
        readings,
        ends_component: false,
    };
    if !well_formed.is_empty() {
        return vec![word(text.to_string(), well_formed)];
    }
    if split.is_empty() {
        return Vec::new();
    }
    (0..fewest_words)
        .map(|i| {
            let mut readings: Vec<Reading> = Vec::new();
            for words in &split {
                if !readings.contains(&words[i]) {
                    readings.push(words[i].clone());
                }
            }
            word(readings[0].text(), readings)
        })
        .collect()
}

/// `WordTools.removeWhiteSpaceIfBracketsAreUnbalanced`.
fn remove_space_inside_brackets(name: &str) -> Result<String, Error> {
    let mut level = 0i64;
    let mut out = String::with_capacity(name.len());
    for c in name.chars() {
        match c {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            ' ' if level > 0 => continue,
            _ => {}
        }
        out.push(c);
    }
    match level {
        0 => Ok(out),
        l if l > 0 => Err(Error::new(format!(
            "Unmatched opening bracket found in :{out}"
        ))),
        _ => Err(Error::new(format!(
            "Unmatched closing bracket found in :{out}"
        ))),
    }
}

/// `[1-9][0-9]?ci`, the CAS collective index, possibly bracketed and repeated.
pub(crate) fn is_collective_index(text: &str) -> bool {
    fn index(text: &[u8]) -> Option<usize> {
        if !matches!(text.first(), Some(b'1'..=b'9')) {
            return None;
        }
        let n = 1 + usize::from(matches!(text.get(1), Some(b'0'..=b'9')));
        let ci = text.get(n..n + 2)?;
        ci.eq_ignore_ascii_case(b"ci").then_some(n + 2)
    }
    let bytes = text.as_bytes();
    if index(bytes) == Some(bytes.len()) {
        return true;
    }
    let mut at = 0;
    while matches!(bytes.get(at), Some(b'[' | b'(' | b'{')) {
        at += 1;
        let mut count = 0;
        while let Some(n) = index(&bytes[at..]) {
            at += n;
            at += usize::from(matches!(bytes.get(at), Some(b',' | b' ')));
            count += 1;
        }
        if count == 0 || !matches!(bytes.get(at), Some(b']' | b')' | b'}')) {
            return false;
        }
        at += 1;
    }
    at > 0 && at == bytes.len()
}

/// Length of a leading `compound with `, `compd. with ` or `and `.
pub(crate) fn compound_with_phrase(text: &str) -> Option<usize> {
    ["compd. with ", "compound with ", "and "]
        .iter()
        .find(|phrase| {
            text.get(..phrase.len())
                .is_some_and(|t| t.eq_ignore_ascii_case(phrase))
        })
        .map(|phrase| phrase.len())
}

fn has_full_or_functional(readings: &[Reading]) -> Result<bool, Error> {
    for reading in readings {
        if reading.word_type()? != WordType::Substituent {
            return Ok(true);
        }
    }
    Ok(false)
}

struct State {
    words: Vec<Word>,
    unparsed: String,
    /// What follows the readings of the word just read.
    working: String,
}

impl State {
    /// Take the readings of the front of `unparsed` as words, if what follows
    /// them may follow a word.
    fn accept(&mut self, readings: Vec<Reading>, parsed: &str) -> Result<bool, Error> {
        if readings.is_empty() {
            return Ok(false);
        }
        let rest = self.working.as_str();
        let spaced_hyphen = rest.len() > 3 && rest.starts_with(" - ");
        if !rest.is_empty() {
            let delimited = rest.starts_with([' ', '-'])
                || (rest.starts_with("; ") && has_full_or_functional(&readings)?);
            if !delimited || (spaced_hyphen && !has_full_or_functional(&readings)?) {
                return Ok(false);
            }
        }
        self.words.extend(split_into_words(readings, parsed));
        if self.working.is_empty() {
            self.unparsed.clear();
            return Ok(true);
        }
        let mixture = self.working.starts_with("; ") || spaced_hyphen;
        let skip = if !mixture {
            1
        } else if self.working.starts_with("; ") {
            2
        } else {
            3
        };
        if mixture {
            let last = self.words.last_mut().ok_or_else(|| Error::new("No word"))?;
            last.ends_component = true;
        }
        self.unparsed = self.working[skip..].to_string();
        Ok(true)
    }

    /// Recover from a word the grammar does not accept.
    fn fix(&mut self, parsed: &str, remove_spaces: bool) -> Result<bool, Error> {
        if let Some(length) = compound_with_phrase(&self.working)
            && match self.words.last() {
                Some(word) => has_full_or_functional(&word.readings)?,
                None => false,
            }
        {
            if let Some(last) = self.words.last_mut() {
                last.ends_component = true;
            }
            self.unparsed = format!("{parsed}{}", &self.working[length..]);
        } else if is_collective_index(&self.working) {
            self.unparsed = parsed.to_string();
        } else if !remove_spaces {
            return Ok(false);
        } else if let Some(rest) = self.working.strip_prefix(" - ") {
            // A spaced hyphen after a substituent is an ordinary hyphen.
            self.unparsed = format!("{parsed}-{rest}");
        } else if !self.remove_space_before()? {
            let Some(space) = self.working.find(' ') else {
                return Ok(false);
            };
            self.unparsed = format!(
                "{parsed}{}{}",
                &self.working[..space],
                &self.working[space + 1..]
            );
        }
        Ok(true)
    }

    /// `benzene sulfonamide` to `benzenesulfonamide`.
    fn remove_space_before(&mut self) -> Result<bool, Error> {
        let Some(last) = self.words.last() else {
            return Ok(false);
        };
        if last.ends_component {
            return Ok(false);
        }
        let joined = format!("{}{}", last.text, self.unparsed);
        let result = get_parses(&joined)?;
        let rest = result.uninterpretable;
        let parsed = &joined[..joined.len() - rest.len()];
        if parsed.len() > last.text.len()
            && !result.readings.is_empty()
            && (rest.is_empty() || rest.starts_with([' ', '-']))
        {
            let unparsed = rest.get(1..).unwrap_or("").to_string();
            self.words.pop();
            self.words.extend(split_into_words(result.readings, parsed));
            self.unparsed = unparsed;
            return Ok(true);
        }
        Ok(false)
    }
}

/// `Tokeniser.tokenize`. `Ok(None)` when part of the name cannot be read.
pub(crate) fn tokenize(name: &str, remove_spaces: bool) -> Result<Option<Vec<Word>>, Error> {
    let unparsed = if remove_spaces {
        remove_space_inside_brackets(name)?
    } else {
        name.to_string()
    };
    let mut state = State {
        words: Vec::new(),
        unparsed,
        working: String::new(),
    };
    // Removing spaces and joining words always shortens the work left, but a
    // bound keeps a surprise from looping.
    for _ in 0..4 * name.len() + 16 {
        if state.unparsed.is_empty() {
            return Ok(Some(state.words));
        }
        let unparsed = state.unparsed.clone();
        let result = get_parses(&unparsed)?;
        state.working = result.uninterpretable.to_string();
        let parsed = &unparsed[..unparsed.len() - state.working.len()];
        if !state.accept(result.readings, parsed)? && !state.fix(parsed, remove_spaces)? {
            return Ok(None);
        }
    }
    Ok(None)
}
