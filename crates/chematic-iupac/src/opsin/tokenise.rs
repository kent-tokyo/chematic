//! `ParseRules`: split a word into tokens, each with its role in the grammar.

use super::lexicon::{Lexicon, Pattern, lexicon};

/// One reading of the front of a word.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseTokens<'a> {
    /// Text of each token (lower case for list tokens).
    pub tokens: Vec<&'a str>,
    /// Index of each token's grammar symbol.
    pub symbols: Vec<u16>,
}

/// What [`parses`] found.
#[derive(Debug)]
pub struct Parses<'a> {
    /// The readings that reach furthest.
    pub parses: Vec<ParseTokens<'a>>,
    /// Bytes of the word that the readings cover.
    pub parsed: usize,
    /// Bytes of the longest partial reading, for error messages.
    pub longest: usize,
}

/// The grammar has too many readings of the word.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TooAmbiguous;

/// Most readings of one word, and most states visited while looking for them.
const MAX_PARSES: usize = 128;
const MAX_STEPS: usize = 200_000;

struct State {
    grammar: u16,
    symbol: u16,
    pos: u32,
    case_sensitive: bool,
    previous: u32,
}

const ROOT: u32 = u32::MAX;

/// Read `word`. `lower` is `word` with ASCII letters in lower case.
pub fn parses<'a>(word: &'a str, lower: &'a str) -> Result<Parses<'a>, TooAmbiguous> {
    let lexicon = lexicon();
    // Every state is kept so that readings can be traced back.
    let mut arena = vec![State {
        grammar: 0,
        symbol: 0,
        pos: 0,
        case_sensitive: true,
        previous: ROOT,
    }];
    let mut stack = vec![0u32];
    let mut found: Vec<u32> = Vec::new();
    let mut best = 0;
    let mut longest = 0;
    while let Some(at) = stack.pop() {
        let (grammar, pos) = {
            let s = &arena[at as usize];
            (usize::from(s.grammar), s.pos as usize)
        };
        if lexicon.grammar.is_accept(grammar) && pos >= best {
            if pos > best {
                found.clear();
                best = pos;
            } else if found.len() > MAX_PARSES {
                return Err(TooAmbiguous);
            }
            found.push(at);
        }
        longest = longest.max(pos);
        expand(
            lexicon, word, lower, at, grammar, pos, &mut arena, &mut stack,
        );
        if arena.len() > MAX_STEPS {
            return Err(TooAmbiguous);
        }
    }
    let parses = found
        .iter()
        .map(|&at| trace(&arena, at, word, lower))
        .collect();
    Ok(Parses {
        parses,
        parsed: best,
        longest,
    })
}

/// Push every state that one more token leads to.
#[allow(clippy::too_many_arguments)]
fn expand(
    lexicon: &Lexicon,
    word: &str,
    lower: &str,
    at: u32,
    grammar: usize,
    pos: usize,
    arena: &mut Vec<State>,
    stack: &mut Vec<u32>,
) {
    let mut push = |next: u16, symbol: u16, pos: usize, case_sensitive: bool| {
        stack.push(arena.len() as u32);
        arena.push(State {
            grammar: next,
            symbol,
            pos: pos as u32,
            case_sensitive,
            previous: at,
        });
    };
    for &(low, high, next) in lexicon.grammar.transitions(grammar) {
        for symbol in low..=high {
            let entry = &lexicon.symbols[usize::from(symbol)];
            entry.token_ends(lower.as_bytes(), pos, |end| push(next, symbol, end, false));
            let matched = match &entry.pattern {
                Pattern::None => None,
                Pattern::Regex(automaton) => automaton.longest_match(word, pos),
                Pattern::NotPrecededByLetter => word
                    .get(..pos)
                    .is_some_and(|w| !w.ends_with(|c: char| c.is_ascii_alphabetic()))
                    .then_some(0),
                Pattern::NotFollowedByLetter => word
                    .get(pos..)
                    .is_some_and(|w| !w.starts_with(|c: char| c.is_ascii_alphabetic()))
                    .then_some(0),
            };
            if let Some(length) = matched {
                push(next, symbol, pos + length, true);
            }
        }
    }
}

fn trace<'a>(arena: &[State], mut at: u32, word: &'a str, lower: &'a str) -> ParseTokens<'a> {
    let mut tokens = Vec::new();
    let mut symbols = Vec::new();
    while arena[at as usize].previous != ROOT {
        let state = &arena[at as usize];
        let from = arena[state.previous as usize].pos as usize;
        let text = if state.case_sensitive { word } else { lower };
        tokens.push(&text[from..state.pos as usize]);
        symbols.push(state.symbol);
        at = state.previous;
    }
    tokens.reverse();
    symbols.reverse();
    ParseTokens { tokens, symbols }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(word: &str) -> Vec<Vec<String>> {
        let lower = word.to_ascii_lowercase();
        let result = parses(word, &lower).expect("not ambiguous");
        result
            .parses
            .iter()
            .map(|p| p.tokens.iter().map(|t| t.to_string()).collect())
            .collect()
    }

    #[test]
    fn splits_like_opsin() {
        assert_eq!(read("ethyl"), [["eth", "yl", ""]]);
        assert!(read("notachemicalword").is_empty());
        assert!(
            read("2-chlorophenol")
                .iter()
                .any(|p| p.iter().any(|t| t == "2-"))
        );
    }
}
