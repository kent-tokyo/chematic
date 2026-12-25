//! The grammar, the token lists and the token regexes, decoded from
//! `lexicon.bin`.

use std::sync::OnceLock;

/// The element a token becomes: tag name and attributes.
#[derive(Debug)]
pub struct TokenElement {
    pub tag: &'static str,
    pub attributes: Vec<(&'static str, &'static str)>,
}

/// `element` value of tokens that only carry syntax.
pub const NO_ELEMENT: u16 = u16::MAX;

/// A deterministic automaton over character codes.
#[derive(Debug, Default)]
pub struct Automaton {
    accept: Vec<bool>,
    /// Ranges of one state are `ranges[offsets[s]..offsets[s + 1]]`.
    offsets: Vec<u32>,
    ranges: Vec<(u16, u16, u16)>,
}

impl Automaton {
    pub fn is_accept(&self, state: usize) -> bool {
        self.accept[state]
    }

    /// Live transitions of `state`, in ascending code order.
    pub fn transitions(&self, state: usize) -> &[(u16, u16, u16)] {
        &self.ranges[self.offsets[state] as usize..self.offsets[state + 1] as usize]
    }

    fn step(&self, state: usize, code: u16) -> Option<usize> {
        let row = self.transitions(state);
        let i = row.partition_point(|&(_, high, _)| high < code);
        row.get(i)
            .filter(|&&(low, _, _)| low <= code)
            .map(|&(_, _, next)| usize::from(next))
    }

    /// Length in bytes of the longest match starting at `from`.
    pub fn longest_match(&self, text: &str, from: usize) -> Option<usize> {
        let mut state = 0;
        let mut best = self.accept[0].then_some(0);
        for (offset, c) in text.get(from..)?.char_indices() {
            let Some(next) = u16::try_from(u32::from(c))
                .ok()
                .and_then(|code| self.step(state, code))
            else {
                break;
            };
            state = next;
            if self.accept[state] {
                best = Some(offset + c.len_utf8());
            }
        }
        best
    }
}

/// Prefix tree of the token strings of one grammar symbol.
#[derive(Debug, Default)]
struct Trie {
    /// Children of a node, sorted by byte.
    children: Vec<Vec<(u8, u32)>>,
    /// `element + 1` when a token ends at the node, else 0.
    element: Vec<u32>,
}

impl Trie {
    fn insert(&mut self, text: &str, element: u16) {
        let mut node = 0;
        if self.children.is_empty() {
            self.children.push(Vec::new());
            self.element.push(0);
        }
        for byte in text.bytes() {
            node = match self.children[node].binary_search_by_key(&byte, |c| c.0) {
                Ok(i) => self.children[node][i].1 as usize,
                Err(i) => {
                    let new = self.children.len();
                    self.children.push(Vec::new());
                    self.element.push(0);
                    self.children[node].insert(i, (byte, new as u32));
                    new
                }
            };
        }
        self.element[node] = u32::from(element) + 1;
    }

    fn walk(&self, node: usize, byte: u8) -> Option<usize> {
        let row = self.children.get(node)?;
        let i = row.binary_search_by_key(&byte, |c| c.0).ok()?;
        Some(row[i].1 as usize)
    }
}

/// How a grammar symbol matches text besides its token list.
#[derive(Debug)]
pub enum Pattern {
    None,
    /// A token regex, matched case sensitively.
    Regex(Automaton),
    /// Empty match when the previous (or next) character is not a letter.
    NotPrecededByLetter,
    NotFollowedByLetter,
}

#[derive(Debug)]
pub struct Symbol {
    pub code: char,
    tokens: Trie,
    pub pattern: Pattern,
    /// Element of the text matched by `pattern`.
    pub pattern_element: u16,
}

impl Symbol {
    /// End positions of the tokens that start at `from`, shortest first.
    pub fn token_ends(&self, lower: &[u8], from: usize, mut found: impl FnMut(usize)) {
        if self.tokens.element.first().is_some_and(|&e| e != 0) {
            found(from);
        }
        let mut node = 0;
        for (offset, &byte) in lower.iter().enumerate().skip(from) {
            let Some(next) = self.tokens.walk(node, byte) else {
                break;
            };
            node = next;
            if self.tokens.element[node] != 0 {
                found(offset + 1);
            }
        }
    }

    /// The element of exactly `text` in the token list.
    pub fn token_element(&self, text: &str) -> Option<u16> {
        let mut node = 0;
        for byte in text.bytes() {
            node = self.tokens.walk(node, byte)?;
        }
        let stored = *self.tokens.element.get(node)?;
        (stored != 0).then(|| (stored - 1) as u16)
    }
}

#[derive(Debug)]
pub struct Lexicon {
    pub elements: Vec<TokenElement>,
    /// Grammar symbols in the order OPSIN tries them.
    pub symbols: Vec<Symbol>,
    /// The grammar of one word, over indexes into `symbols`.
    pub grammar: Automaton,
}

struct Reader(&'static [u8]);

impl Reader {
    fn bytes(&mut self, n: usize) -> &'static [u8] {
        let (head, tail) = self.0.split_at(n);
        self.0 = tail;
        head
    }

    fn u8(&mut self) -> u8 {
        self.bytes(1)[0]
    }

    fn u16(&mut self) -> u16 {
        let b = self.bytes(2);
        u16::from_le_bytes([b[0], b[1]])
    }

    fn u32(&mut self) -> u32 {
        let b = self.bytes(4);
        u32::from_le_bytes([b[0], b[1], b[2], b[3]])
    }

    fn text(&mut self) -> &'static str {
        let n = usize::from(self.u16());
        std::str::from_utf8(self.bytes(n)).expect("generated table is UTF-8")
    }

    fn automaton(&mut self) -> Automaton {
        let states = usize::from(self.u16());
        let mut a = Automaton {
            accept: Vec::with_capacity(states),
            offsets: Vec::with_capacity(states + 1),
            ranges: Vec::new(),
        };
        a.offsets.push(0);
        for _ in 0..states {
            a.accept.push(self.u8() != 0);
            for _ in 0..self.u16() {
                a.ranges.push((self.u16(), self.u16(), self.u16()));
            }
            a.offsets.push(a.ranges.len() as u32);
        }
        a
    }
}

fn decode(data: &'static [u8]) -> Lexicon {
    let mut r = Reader(data);
    let elements = (0..r.u16())
        .map(|_| {
            let tag = r.text();
            let attributes = (0..r.u8()).map(|_| (r.text(), r.text())).collect();
            TokenElement { tag, attributes }
        })
        .collect();
    let symbols = (0..r.u16())
        .map(|_| {
            let code = char::from_u32(r.u32()).expect("generated symbol");
            let mut tokens = Trie::default();
            for _ in 0..r.u32() {
                let text = r.text();
                tokens.insert(text, r.u16());
            }
            let kind = r.u8();
            let pattern_element = r.u16();
            let pattern = match (kind, code) {
                (1, _) => Pattern::Regex(r.automaton()),
                (2, '\u{102}') => Pattern::NotPrecededByLetter,
                (2, '\u{103}') => Pattern::NotFollowedByLetter,
                _ => Pattern::None,
            };
            Symbol {
                code,
                tokens,
                pattern,
                pattern_element,
            }
        })
        .collect();
    let grammar = r.automaton();
    Lexicon {
        elements,
        symbols,
        grammar,
    }
}

/// The decoded tables.
pub fn lexicon() -> &'static Lexicon {
    static LEXICON: OnceLock<Lexicon> = OnceLock::new();
    LEXICON.get_or_init(|| decode(include_bytes!("lexicon.bin")))
}
