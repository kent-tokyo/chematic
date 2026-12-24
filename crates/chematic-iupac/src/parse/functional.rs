//! Functional class names: the class word after (or ending) a substituent
//! name, such as `benzyl bromide`, `dimethyl sulfoxide`, `acetic anhydride`,
//! `triethylamine` or `phenylboronic acid`, and the esters of a few acids
//! whose anions have retained names.

use super::assemble::{self, Fragment};
use super::grammar::{Kind, Parser, Prefix};
use super::graph::Graph;
use super::{NameError, NameErrorKind};
use core::ops::Range;

const B: u8 = 5;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const P: u8 = 15;
const S: u8 = 16;

/// Class words that follow one substituent word, with the atom they stand for.
const CLASSES: &[(&str, Class)] = &[
    ("fluoride", Class::Atom(9)),
    ("chloride", Class::Atom(17)),
    ("bromide", Class::Atom(35)),
    ("iodide", Class::Atom(53)),
    ("alcohol", Class::Atom(O)),
    ("cyanide", Class::Cyanide),
];

#[derive(Clone, Copy)]
enum Class {
    Atom(u8),
    Cyanide,
}

/// A word of the name and where it starts.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub(super) text: &'a str,
    pub(super) start: usize,
}

impl Piece<'_> {
    fn span(&self) -> Range<usize> {
        self.start..self.start + self.text.len()
    }

    /// The word as one substituent.
    fn fragment(&self) -> Result<Fragment, NameError> {
        let shift = |mut e: NameError| {
            e.span = e.span.start + self.start..e.span.end + self.start;
            e
        };
        let group = Parser::new(self.text).name(true).map_err(shift)?;
        assemble::build(&group, true).map_err(shift)
    }
}

fn unsupported(span: Range<usize>) -> NameError {
    NameError {
        kind: NameErrorKind::Unsupported,
        span,
    }
}

/// Bond `fragment` to `on`.
fn attach(
    graph: &mut Graph,
    on: usize,
    fragment: &Fragment,
    span: &Range<usize>,
) -> Result<(), NameError> {
    let root = graph.merge(&fragment.graph, fragment.attach, span)?;
    graph.bond(on, root, 1, span)
}

fn oxygen(
    graph: &mut Graph,
    on: usize,
    order: u8,
    charge: i8,
    span: &Range<usize>,
) -> Result<usize, NameError> {
    let o = graph.atom(O, charge, span)?;
    graph.bond(on, o, order, span)?;
    Ok(o)
}

/// `halide`, `cyanide` or `alcohol` after one substituent word.
fn simple_class(class: Class, word: Piece<'_>) -> Result<Graph, NameError> {
    let fragment = word.fragment()?;
    let span = word.span();
    let mut graph = fragment.graph;
    match class {
        Class::Atom(element) => {
            let atom = graph.atom(element, 0, &span)?;
            graph.bond(fragment.attach, atom, 1, &span)?;
        }
        Class::Cyanide => {
            let carbon = graph.atom(C, 0, &span)?;
            graph.bond(fragment.attach, carbon, 1, &span)?;
            let nitrogen = graph.atom(N, 0, &span)?;
            graph.bond(carbon, nitrogen, 3, &span)?;
        }
    }
    Ok(graph)
}

/// One or two substituent words (`diethyl`, `ethyl methyl`) as two fragments.
fn two(words: &[Piece<'_>]) -> Option<Result<[Fragment; 2], NameError>> {
    let of = |word: Piece<'_>| word.fragment();
    Some(match words {
        [a, b] => of(*a).and_then(|a| Ok([a, of(*b)?])),
        [word] => {
            let text = word.text.strip_prefix("di")?;
            let rest = Piece {
                text,
                start: word.start + 2,
            };
            of(rest).and_then(|a| Ok([a, of(rest)?]))
        }
        _ => return None,
    })
}

/// `dimethyl ketone`, `dimethyl sulfoxide`, `diphenyl sulfone`.
fn between(
    center: u8,
    oxygens: usize,
    fragments: &[Fragment; 2],
    span: &Range<usize>,
) -> Result<Graph, NameError> {
    let mut graph = Graph::default();
    let atom = graph.atom(center, 0, span)?;
    if center == S {
        graph.set_valence(atom, 2 + 2 * oxygens as u8);
    }
    for _ in 0..oxygens {
        oxygen(&mut graph, atom, 2, 0, span)?;
    }
    for fragment in fragments {
        attach(&mut graph, atom, fragment, span)?;
    }
    Ok(graph)
}

/// `acetic anhydride`, `methanesulfonic anhydride`: one acid, twice.
fn anhydride(acid: Piece<'_>) -> Result<Graph, NameError> {
    let span = acid.span();
    let retained = [
        ("acetic", "acetyl"),
        ("propionic", "propionyl"),
        ("propanoic", "propanoyl"),
        ("butyric", "butyryl"),
        ("benzoic", "benzoyl"),
    ];
    let acyl = retained
        .iter()
        .find_map(|(a, yl)| {
            let head = acid.text.strip_suffix(a)?;
            Some(format!("{head}{yl}"))
        })
        .or_else(|| Some(format!("{}anoyl", acid.text.strip_suffix("anoic")?)))
        .or_else(|| Some(format!("{}sulfonyl", acid.text.strip_suffix("sulfonic")?)))
        .ok_or_else(|| unsupported(span.clone()))?;
    let fragment = Piece {
        text: &acyl,
        start: 0,
    }
    .fragment()
    .map_err(|_| unsupported(span.clone()))?;
    let mut graph = Graph::default();
    let bridge = graph.atom(O, 0, &span)?;
    attach(&mut graph, bridge, &fragment, &span)?;
    attach(&mut graph, bridge, &fragment, &span)?;
    Ok(graph)
}

/// `phenylboronic acid`.
fn boronic_acid(word: Piece<'_>) -> Result<Graph, NameError> {
    let span = word.span();
    let fragment = word.fragment()?;
    let mut graph = Graph::default();
    let boron = graph.atom(B, 0, &span)?;
    oxygen(&mut graph, boron, 1, 0, &span)?;
    oxygen(&mut graph, boron, 1, 0, &span)?;
    attach(&mut graph, boron, &fragment, &span)?;
    Ok(graph)
}

/// `triethylamine`, `N,N-diisopropylethylamine`, `triphenylphosphine`: the
/// substituents of one nitrogen or phosphorus.
fn amine(element: u8, stem: Piece<'_>) -> Result<Graph, NameError> {
    let span = stem.span();
    let shift = |mut e: NameError| {
        e.span = e.span.start + stem.start..e.span.end + stem.start;
        e
    };
    let prefixes: Vec<Prefix> = Parser::new(stem.text).substituents().map_err(shift)?;
    let count: usize = prefixes.iter().map(|p| p.count).sum();
    // With several kinds and no `N`, `dimethylethylamine` is also the amine
    // of a substituted ethyl.
    let (last, earlier) = prefixes
        .split_last()
        .ok_or_else(|| unsupported(span.clone()))?;
    let marked = earlier
        .iter()
        .all(|p| p.locants.nitrogen == p.count && p.locants.values.is_empty());
    if !marked {
        return Err(NameError {
            kind: NameErrorKind::Ambiguous,
            span,
        });
    }
    if count > 3 || !last.locants.is_empty() {
        return Err(unsupported(span));
    }
    let mut graph = Graph::default();
    let center = graph.atom(element, 0, &span)?;
    for prefix in &prefixes {
        let Kind::Group(group) = &prefix.kind else {
            return Err(unsupported(span));
        };
        let fragment = assemble::build(group, true).map_err(shift)?;
        for _ in 0..prefix.count {
            attach(&mut graph, center, &fragment, &span)?;
        }
    }
    Ok(graph)
}

/// The carbon skeleton of a retained acid anion, with its anionic oxygens in
/// the graph in order.
fn anion(word: Piece<'_>) -> Option<Result<Graph, NameError>> {
    let span = word.span();
    let build = |spacer: usize| -> Result<Graph, NameError> {
        // `oxalate`, `malonate`, `succinate`: two carboxylates.
        let mut graph = Graph::default();
        let mut carbons = Vec::new();
        for _ in 0..spacer + 2 {
            carbons.push(graph.atom(C, 0, &span)?);
        }
        for pair in carbons.windows(2) {
            graph.bond(pair[0], pair[1], 1, &span)?;
        }
        for &end in [carbons[0], carbons[spacer + 1]].iter() {
            oxygen(&mut graph, end, 2, 0, &span)?;
            oxygen(&mut graph, end, 1, -1, &span)?;
        }
        Ok(graph)
    };
    let carbonate = |other: Option<u8>| -> Result<Graph, NameError> {
        let mut graph = Graph::default();
        let carbon = graph.atom(C, 0, &span)?;
        oxygen(&mut graph, carbon, 2, 0, &span)?;
        match other {
            None => {
                oxygen(&mut graph, carbon, 1, -1, &span)?;
            }
            Some(element) => {
                let atom = graph.atom(element, 0, &span)?;
                graph.bond(carbon, atom, 1, &span)?;
            }
        }
        oxygen(&mut graph, carbon, 1, -1, &span)?;
        Ok(graph)
    };
    let acrylate = |methyl: bool| -> Result<Graph, NameError> {
        let mut graph = Graph::default();
        let carbon = graph.atom(C, 0, &span)?;
        oxygen(&mut graph, carbon, 2, 0, &span)?;
        oxygen(&mut graph, carbon, 1, -1, &span)?;
        let alpha = graph.atom(C, 0, &span)?;
        graph.bond(carbon, alpha, 1, &span)?;
        let beta = graph.atom(C, 0, &span)?;
        graph.bond(alpha, beta, 2, &span)?;
        if methyl {
            let side = graph.atom(C, 0, &span)?;
            graph.bond(alpha, side, 1, &span)?;
        }
        Ok(graph)
    };
    let dicarbonate = || -> Result<Graph, NameError> {
        let mut graph = Graph::default();
        let bridge = graph.atom(O, 0, &span)?;
        for _ in 0..2 {
            let carbon = graph.atom(C, 0, &span)?;
            graph.bond(bridge, carbon, 1, &span)?;
            oxygen(&mut graph, carbon, 2, 0, &span)?;
            oxygen(&mut graph, carbon, 1, -1, &span)?;
        }
        Ok(graph)
    };
    Some(match word.text {
        "carbonate" => carbonate(None),
        "carbamate" => carbonate(Some(N)),
        "chloroformate" => carbonate(Some(17)),
        "dicarbonate" => dicarbonate(),
        "oxalate" => build(0),
        "malonate" => build(1),
        "succinate" => build(2),
        "acrylate" => acrylate(false),
        "methacrylate" => acrylate(true),
        _ => return None,
    })
}

/// `diethyl malonate`, `tert-butyl carbamate`, `di-tert-butyl dicarbonate`.
fn ester(mut graph: Graph, words: &[Piece<'_>], span: &Range<usize>) -> Result<Graph, NameError> {
    let oxygens = graph.anions();
    let fragments: Vec<Fragment> = match words {
        // `diethyl`, `di-tert-butyl`
        [word] if oxygens.len() == 2 => {
            let text = word
                .text
                .strip_prefix("di")
                .ok_or_else(|| unsupported(span.clone()))?;
            let text = text.strip_prefix('-').unwrap_or(text);
            let rest = Piece {
                text,
                start: word.start + word.text.len() - text.len(),
            };
            vec![rest.fragment()?, rest.fragment()?]
        }
        [word] => vec![word.fragment()?],
        // With two different alkyls it is not said which group gets which,
        // unless the two acid groups are alike, as they are here.
        [a, b] => vec![a.fragment()?, b.fragment()?],
        _ => return Err(unsupported(span.clone())),
    };
    if fragments.len() != oxygens.len() {
        return Err(unsupported(span.clone()));
    }
    for (&o, fragment) in oxygens.iter().zip(&fragments) {
        graph.neutralize(o);
        attach(&mut graph, o, fragment, span)?;
    }
    Ok(graph)
}

/// The structure of a functional class name, or `None` if the name is not one.
pub(super) fn structure(words: &[Piece<'_>]) -> Option<Result<Graph, NameError>> {
    let (&last, before) = words.split_last()?;
    let span = words[0].start..last.start + last.text.len();
    if before.is_empty() {
        let (element, stem) = [(N, "amine"), (P, "phosphine")]
            .into_iter()
            .find_map(|(element, end)| Some((element, last.text.strip_suffix(end)?)))?;
        if !stem.ends_with("yl") {
            return None;
        }
        let stem = Piece {
            text: stem,
            start: last.start,
        };
        return Some(amine(element, stem));
    }
    if let Some(&(_, class)) = CLASSES.iter().find(|(word, _)| *word == last.text) {
        let [word] = before else {
            return Some(Err(unsupported(span)));
        };
        return Some(simple_class(class, *word));
    }
    if let Some((center, oxygens)) = match last.text {
        "ketone" => Some((C, 1)),
        "sulfoxide" => Some((S, 1)),
        "sulfone" => Some((S, 2)),
        _ => None,
    } {
        return Some(match two(before) {
            Some(fragments) => fragments.and_then(|f| between(center, oxygens, &f, &span)),
            None => Err(unsupported(span)),
        });
    }
    if let [word] = before {
        if last.text == "anhydride" {
            return Some(anhydride(*word));
        }
        if last.text == "acid" && word.text.ends_with("boronic") {
            let stem = Piece {
                text: word.text.strip_suffix("boronic")?,
                start: word.start,
            };
            return Some(boronic_acid(stem));
        }
    }
    let graph = anion(last)?;
    Some(graph.and_then(|graph| ester(graph, before, &span)))
}
