//! Names of more than one word: acids, esters, ethers and 1:1 salts.

use super::assemble;
use super::functional::{self, Piece};
use super::grammar::{Group, Kind, Parser, Suffix};
use super::graph::Graph;
use super::ring_names;
use super::{NameError, NameErrorKind};
use core::ops::Range;

/// Cations that form a 1:1 salt.
const CATIONS: &[(&str, u8)] = &[
    ("lithium", 3),
    ("sodium", 11),
    ("potassium", 19),
    ("rubidium", 37),
    ("caesium", 55),
    ("cesium", 55),
    ("ammonium", 7),
];

const HALIDES: &[(&str, u8)] = &[
    ("fluoride", 9),
    ("chloride", 17),
    ("bromide", 35),
    ("iodide", 53),
];

fn lookup(table: &[(&str, u8)], word: &str) -> Option<u8> {
    table.iter().find(|(w, _)| *w == word).map(|&(_, z)| z)
}

/// A word of the name and where it starts.
#[derive(Clone, Copy)]
struct Word<'a> {
    text: &'a str,
    start: usize,
}

impl Word<'_> {
    fn span(&self) -> Range<usize> {
        self.start..self.start + self.text.len()
    }

    fn error(&self, kind: NameErrorKind) -> NameError {
        NameError {
            kind,
            span: self.span(),
        }
    }

    fn parse(&self, substituent: bool) -> Result<Group, NameError> {
        Parser::new(self.text).name(substituent).map_err(|mut e| {
            e.span = e.span.start + self.start..e.span.end + self.start;
            e
        })
    }
}

/// How many acid groups the group's suffix writes as anions.
fn anions(group: &Group) -> usize {
    group
        .suffix
        .as_ref()
        .filter(|s| s.anion)
        .map_or(0, |s: &Suffix| s.count)
}

pub(super) fn structure(text: &str) -> Result<Graph, NameError> {
    let whole = Word { text, start: 0 };
    let mut start = 0;
    let words: Vec<Word> = text
        .split(' ')
        .map(|text| {
            let word = Word { text, start };
            start += text.len() + 1;
            word
        })
        .collect();
    let salt = words.len() > 1 && lookup(CATIONS, words[0].text).is_some();
    let pieces: Vec<Piece> = words
        .iter()
        .map(|w| Piece {
            text: w.text,
            start: w.start,
        })
        .collect();
    if !salt && let Some(result) = functional::structure(&pieces) {
        return result;
    }
    let (first, last) = match words.as_slice() {
        [first, .., last] => (*first, *last),
        _ => return ring_names::structure(text).unwrap_or_else(|| single(whole, 0)),
    };
    if last.text == "acid" {
        return single(whole, 0);
    }
    // `... hydrochloride`
    if let Some(z) = match last.text {
        "hydrochloride" => Some(17),
        "hydrobromide" => Some(35),
        _ => None,
    } {
        let end = last.start - 1;
        let mut graph = single(
            Word {
                text: text.get(..end).unwrap_or(""),
                start: 0,
            },
            0,
        )?;
        graph.atom(z, 0, &last.span())?;
        return Ok(graph);
    }
    if let Some(z) = lookup(CATIONS, first.text) {
        if words.len() != 2 {
            return Err(whole.error(NameErrorKind::Unsupported));
        }
        let halide = lookup(HALIDES, last.text).or((last.text == "hydroxide").then_some(8));
        let mut graph = match halide {
            Some(x) => {
                let mut graph = Graph::default();
                let anion = graph.atom(x, -1, &last.span())?;
                if x == 8 {
                    graph.set_hydrogens(anion, 1);
                }
                graph
            }
            None => single(last, 1)?,
        };
        graph.atom(z, 1, &first.span())?;
        return Ok(graph);
    }
    let substituents = words.get(..words.len() - 1).unwrap_or(&[]);
    // `diethyl ether`, `ethyl methyl sulfide`
    if let Some(element) = match last.text {
        "ether" => Some(8),
        "sulfide" => Some(16),
        _ => None,
    } {
        return bridged(element, whole, substituents);
    }
    ester(whole, substituents, last)
}

/// A one-word or `... acid` name with `charge` anionic groups.
fn single(word: Word, charge: usize) -> Result<Graph, NameError> {
    let group = word.parse(false)?;
    // `sodium ethylacetate` is as likely ethyl acetate written together.
    let joined = charge > 0
        && group
            .prefixes
            .iter()
            .any(|p| p.locants.is_empty() && matches!(p.kind, Kind::Group(_)));
    if joined {
        return Err(word.error(NameErrorKind::Ambiguous));
    }
    if anions(&group) != charge {
        return Err(word.error(NameErrorKind::Unsupported));
    }
    Ok(assemble::build(&group, false)?.graph)
}

/// The substituent words before `ether` or an anion: each with the number of
/// copies it stands for.
fn substituent_words(words: &[Word]) -> Result<Vec<(Group, usize)>, NameError> {
    let mut groups = Vec::new();
    for word in words {
        match word.parse(true) {
            Ok(group) => groups.push((group, 1)),
            Err(error) => {
                // `dimethyl`
                let (rest, count) = [("di", 2), ("tri", 3)]
                    .into_iter()
                    .find_map(|(m, n)| Some((word.text.strip_prefix(m)?, n)))
                    .ok_or_else(|| error.clone())?;
                let rest = Word {
                    text: rest,
                    start: word.start + word.text.len() - rest.len(),
                };
                groups.push((rest.parse(true).map_err(|_| error)?, count));
            }
        }
    }
    Ok(groups)
}

/// Two substituents on an oxygen or a sulfur.
fn bridged(element: u8, whole: Word, words: &[Word]) -> Result<Graph, NameError> {
    let groups = substituent_words(words)?;
    let unsupported = whole.error(NameErrorKind::Unsupported);
    if groups.iter().map(|g| g.1).sum::<usize>() != 2 {
        return Err(unsupported);
    }
    let span = whole.span();
    let mut graph = Graph::default();
    let center = graph.atom(element, 0, &span)?;
    for (group, count) in &groups {
        let fragment = assemble::build(group, true)?;
        for _ in 0..*count {
            let root = graph.merge(&fragment.graph, fragment.attach, &span)?;
            graph.bond(center, root, 1, &span)?;
        }
    }
    Ok(graph)
}

/// `methyl acetate`, `dimethyl butanedioate`.
fn ester(whole: Word, words: &[Word], last: Word) -> Result<Graph, NameError> {
    let acid = last.parse(false)?;
    let groups = substituent_words(words)?;
    let count: usize = groups.iter().map(|g| g.1).sum();
    if anions(&acid) != count || count == 0 {
        return Err(whole.error(NameErrorKind::Unsupported));
    }
    // With several different alkyls it is not said which acid group gets which.
    if groups.len() > 1 {
        return Err(whole.error(NameErrorKind::Ambiguous));
    }
    let span = whole.span();
    let mut graph = assemble::build(&acid, false)?.graph;
    let mut oxygens = graph.anions().into_iter();
    for (group, count) in &groups {
        let fragment = assemble::build(group, true)?;
        for _ in 0..*count {
            let root = graph.merge(&fragment.graph, fragment.attach, &span)?;
            let oxygen = oxygens
                .next()
                .ok_or_else(|| whole.error(NameErrorKind::Unsupported))?;
            graph.neutralize(oxygen);
            graph.bond(oxygen, root, 1, &span)?;
        }
    }
    Ok(graph)
}
