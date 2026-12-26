//! Text to a tree of parts: locants, prefixes, one parent and its suffix.

use super::ring_systems::{self, RingSystem};
use super::{NameError, NameErrorKind};
use core::ops::Range;

/// Deepest nesting of parentheses.
const MAX_DEPTH: usize = 12;
/// Largest locant and multiplier that can mean anything here.
const MAX_NUMBER: usize = 99;

/// Chain stems by carbon count. Longer stems come before their own tails.
const STEMS: &[(&str, usize)] = &[
    ("undec", 11),
    ("dodec", 12),
    ("tridec", 13),
    ("tetradec", 14),
    ("pentadec", 15),
    ("hexadec", 16),
    ("heptadec", 17),
    ("octadec", 18),
    ("nonadec", 19),
    ("eicos", 20),
    ("icos", 20),
    ("meth", 1),
    ("eth", 2),
    ("prop", 3),
    ("but", 4),
    ("pent", 5),
    ("hex", 6),
    ("hept", 7),
    ("oct", 8),
    ("non", 9),
    ("dec", 10),
];

/// Carbons a chain stem such as `oct` stands for.
pub(super) fn stem_carbons(stem: &str) -> Option<usize> {
    STEMS.iter().find(|(s, _)| *s == stem).map(|&(_, n)| n)
}

const MULTIPLIERS: &[(&str, usize)] = &[
    ("di", 2),
    ("tri", 3),
    ("tetra", 4),
    ("penta", 5),
    ("hexa", 6),
    ("hepta", 7),
    ("octa", 8),
    ("nona", 9),
    ("deca", 10),
];

const ENCLOSED_MULTIPLIERS: &[(&str, usize)] = &[("bis", 2), ("tris", 3), ("tetrakis", 4)];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Simple {
    Fluoro,
    Chloro,
    Bromo,
    Iodo,
    Hydroxy,
    Amino,
    Oxo,
    Nitro,
    Cyano,
    /// `silyl`: what precedes it is on a silicon.
    Silyl,
}

const SIMPLE: &[(&str, Simple)] = &[
    ("fluoro", Simple::Fluoro),
    ("chloro", Simple::Chloro),
    ("bromo", Simple::Bromo),
    ("iodo", Simple::Iodo),
    ("hydroxy", Simple::Hydroxy),
    ("amino", Simple::Amino),
    ("oxo", Simple::Oxo),
    ("nitro", Simple::Nitro),
    ("cyano", Simple::Cyano),
    ("silyl", Simple::Silyl),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SuffixKind {
    Ol,
    Thiol,
    Amine,
    Al,
    One,
    OicAcid,
    Nitrile,
    CarboxylicAcid,
    Carbaldehyde,
    Carbonitrile,
    Amide,
    Carboxamide,
    SulfonicAcid,
    Sulfonamide,
}

/// Anion spellings of the acid suffixes.
const ANION_SUFFIXES: &[(&str, bool, SuffixKind)] = &[
    ("oate", false, SuffixKind::OicAcid),
    ("carboxylate", true, SuffixKind::CarboxylicAcid),
    ("sulfonate", true, SuffixKind::SulfonicAcid),
];

/// Retained parents: word, carbons, suffix on carbon 1 or group on the ring.
const RETAINED_PARENTS: &[(&str, usize, Retained)] = &[
    (
        "formonitrile",
        1,
        Retained::Suffix(SuffixKind::Nitrile, false),
    ),
    (
        "benzoic acid",
        6,
        Retained::Suffix(SuffixKind::CarboxylicAcid, false),
    ),
    (
        "benzoate",
        6,
        Retained::Suffix(SuffixKind::CarboxylicAcid, true),
    ),
    (
        "benzaldehyde",
        6,
        Retained::Suffix(SuffixKind::Carbaldehyde, false),
    ),
    (
        "benzamide",
        6,
        Retained::Suffix(SuffixKind::Carboxamide, false),
    ),
    (
        "benzonitrile",
        6,
        Retained::Suffix(SuffixKind::Carbonitrile, false),
    ),
    ("phenol", 6, Retained::Suffix(SuffixKind::Ol, false)),
    ("aniline", 6, Retained::Suffix(SuffixKind::Amine, false)),
    ("toluene", 6, Retained::Methyl),
    ("anisole", 6, Retained::Methoxy),
    (
        "formic acid",
        1,
        Retained::Suffix(SuffixKind::OicAcid, false),
    ),
    ("formate", 1, Retained::Suffix(SuffixKind::OicAcid, true)),
    ("formamide", 1, Retained::Suffix(SuffixKind::Amide, false)),
    ("formaldehyde", 1, Retained::Suffix(SuffixKind::Al, false)),
    (
        "acetic acid",
        2,
        Retained::Suffix(SuffixKind::OicAcid, false),
    ),
    ("acetate", 2, Retained::Suffix(SuffixKind::OicAcid, true)),
    ("acetamide", 2, Retained::Suffix(SuffixKind::Amide, false)),
    ("acetaldehyde", 2, Retained::Suffix(SuffixKind::Al, false)),
    (
        "acetonitrile",
        2,
        Retained::Suffix(SuffixKind::Nitrile, false),
    ),
    ("acetone", 3, Retained::Acetone),
    (
        "propionic acid",
        3,
        Retained::Suffix(SuffixKind::OicAcid, false),
    ),
    ("propionate", 3, Retained::Suffix(SuffixKind::OicAcid, true)),
    (
        "butyric acid",
        4,
        Retained::Suffix(SuffixKind::OicAcid, false),
    ),
    ("butyrate", 4, Retained::Suffix(SuffixKind::OicAcid, true)),
    ("urea", 1, Retained::Urea),
];

#[derive(Debug, Clone, Copy)]
enum Retained {
    Suffix(SuffixKind, bool),
    Methyl,
    Methoxy,
    Acetone,
    Urea,
}

/// Suffix spellings and whether the hydrocarbon keeps its `e` before them.
const SUFFIXES: &[(&str, bool, SuffixKind)] = &[
    ("amide", false, SuffixKind::Amide),
    ("carboxamide", true, SuffixKind::Carboxamide),
    ("sulfonic acid", true, SuffixKind::SulfonicAcid),
    ("sulfonamide", true, SuffixKind::Sulfonamide),
    ("ol", false, SuffixKind::Ol),
    ("thiol", true, SuffixKind::Thiol),
    ("amine", false, SuffixKind::Amine),
    ("al", false, SuffixKind::Al),
    ("one", false, SuffixKind::One),
    ("oic acid", false, SuffixKind::OicAcid),
    ("nitrile", true, SuffixKind::Nitrile),
    ("carboxylic acid", true, SuffixKind::CarboxylicAcid),
    ("carbaldehyde", true, SuffixKind::Carbaldehyde),
    ("carbonitrile", true, SuffixKind::Carbonitrile),
];

#[derive(Debug, Clone, Default)]
pub(super) struct Locants {
    pub(super) values: Vec<usize>,
    /// How many `N` locants were written.
    pub(super) nitrogen: usize,
    /// Indicated hydrogens: the `1` of `1H-` or `(1H)`.
    pub(super) indicated: Vec<usize>,
    /// `o-`, `m-` or `p-`: the ring distance from the other group.
    pub(super) relative: Option<usize>,
    pub(super) span: Range<usize>,
}

#[derive(Debug)]
pub(super) struct Unsaturation {
    /// 2 for `ene`, 3 for `yne`.
    pub(super) order: u8,
    pub(super) count: usize,
    pub(super) locants: Locants,
    pub(super) span: Range<usize>,
}

#[derive(Debug)]
pub(super) struct Suffix {
    pub(super) kind: SuffixKind,
    /// The acid as its anion (`-ate`), in an ester or a salt.
    pub(super) anion: bool,
    pub(super) count: usize,
    pub(super) locants: Locants,
    pub(super) span: Range<usize>,
}

/// What sits between a substituent's chain or ring and the atom it is on, in
/// order from the chain outwards.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Link {
    /// `=O` on the attach carbon (`acetyl`).
    Acyl,
    /// `C(=O)` (`benzoyl`, `methoxycarbonyl`).
    Carbonyl,
    /// `CH2` (`benzyl`).
    Methylene,
    Oxy,
    Sulfanyl,
    Sulfinyl,
    Sulfonyl,
}

const LINKS: &[(&str, Link)] = &[
    ("oxy", Link::Oxy),
    ("carbonyl", Link::Carbonyl),
    ("sulfonyl", Link::Sulfonyl),
    ("sulfinyl", Link::Sulfinyl),
    ("sulfanyl", Link::Sulfanyl),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Core {
    Chain,
    Ring,
    Benzene,
    /// The nitrogen of a substituted `amino`.
    Nitrogen,
    /// The silicon of a `silyl`.
    Silicon,
    /// `N-C(=O)-N`; the nitrogens are locants 1 and 3.
    Urea,
    /// A ring system whose double bonds are placed last.
    Named(&'static RingSystem),
}

/// A parent chain or ring with everything attached to it. A substituent is a
/// group whose `attach` is the locant of its free valence.
#[derive(Debug)]
pub(super) struct Group {
    pub(super) prefixes: Vec<Prefix>,
    pub(super) carbons: usize,
    pub(super) core: Core,
    pub(super) links: Vec<Link>,
    /// Positions of a named ring written with an indicated hydrogen.
    pub(super) indicated: Vec<usize>,
    /// `isopropyl` and the like, whose carbons no locant outside can name.
    pub(super) retained: bool,
    pub(super) unsaturations: Vec<Unsaturation>,
    pub(super) suffix: Option<Suffix>,
    pub(super) attach: usize,
    pub(super) span: Range<usize>,
}

#[derive(Debug)]
pub(super) enum Kind {
    Simple(Simple),
    Group(Box<Group>),
    /// `hydro`: one more saturated position of a named ring.
    Hydro,
}

#[derive(Debug)]
pub(super) struct Prefix {
    pub(super) kind: Kind,
    pub(super) count: usize,
    pub(super) locants: Locants,
    pub(super) span: Range<usize>,
    /// Written straight after another prefix (`aminomethyl`), so that
    /// without a locant of its own it may belong to that prefix.
    pub(super) glued: bool,
}

/// What one step inside a group read.
enum Part {
    Prefix(Box<Prefix>),
    Parent(Box<Group>),
}

pub(super) struct Parser<'a> {
    text: &'a str,
    pos: usize,
}

impl<'a> Parser<'a> {
    pub(super) fn new(text: &'a str) -> Self {
        Self { text, pos: 0 }
    }

    /// A one-word or `... acid` name, or with `substituent` a word such as
    /// `ethyl` that stands before another one.
    pub(super) fn name(mut self, substituent: bool) -> Result<Group, NameError> {
        let group = self.group(0, substituent)?;
        if self.pos != self.text.len() {
            return Err(self.unsupported());
        }
        Ok(group)
    }

    fn rest(&self) -> &'a str {
        self.text.get(self.pos..).unwrap_or("")
    }

    fn eat(&mut self, token: &str) -> bool {
        let found = self.rest().starts_with(token);
        if found {
            self.pos += token.len();
        }
        found
    }

    fn error(&self, kind: NameErrorKind, start: usize) -> NameError {
        NameError {
            kind,
            span: start..self.pos.max(start),
        }
    }

    fn unsupported(&self) -> NameError {
        NameError {
            kind: NameErrorKind::Unsupported,
            span: self.pos..self.text.len(),
        }
    }

    /// `1,2,3-`, `N,N-`, `o-`, or nothing.
    fn locants(&mut self) -> Result<Locants, NameError> {
        let start = self.pos;
        let mut locants = Locants::default();
        for (word, distance) in [("o-", 1), ("m-", 2), ("p-", 3)] {
            if self.eat(word) {
                locants.relative = Some(distance);
                locants.span = start..self.pos;
                return Ok(locants);
            }
        }
        loop {
            if self.rest().starts_with("n,") || self.rest().starts_with("n-") {
                self.pos += 1;
                locants.nitrogen += 1;
            } else if self.rest().starts_with(|c: char| c.is_ascii_digit()) {
                let mut value = 0;
                while let Some(d) = self.rest().chars().next().and_then(|c| c.to_digit(10)) {
                    value = value * 10 + d as usize;
                    self.pos += 1;
                    if value > MAX_NUMBER {
                        return Err(self.error(NameErrorKind::Locant, start));
                    }
                }
                // `1H-` and `(1H)`
                if self.eat("h") {
                    locants.indicated.push(value);
                    if !self.eat("-") {
                        return Err(self.error(NameErrorKind::Locant, start));
                    }
                    continue;
                }
                locants.values.push(value);
                locants.indicated.extend(self.enclosed_hydrogens());
            } else {
                break;
            }
            if locants.values.len() + locants.nitrogen > MAX_NUMBER {
                return Err(self.error(NameErrorKind::TooLarge, start));
            }
            if !self.eat(",") {
                if !self.eat("-") {
                    return Err(self.error(NameErrorKind::Locant, start));
                }
                break;
            }
        }
        locants.span = start..self.pos;
        Ok(locants)
    }

    /// `(1H)` or `(1H,3H)` after a locant; nothing if it is something else.
    fn enclosed_hydrogens(&mut self) -> Vec<usize> {
        let Some((inside, _)) = self
            .rest()
            .strip_prefix('(')
            .and_then(|r| r.split_once(')'))
        else {
            return Vec::new();
        };
        let values: Option<Vec<usize>> = inside
            .split(',')
            .map(|part| {
                part.strip_suffix('h')?
                    .parse()
                    .ok()
                    .filter(|&n| n <= MAX_NUMBER)
            })
            .collect();
        match values {
            Some(values) if values.len() <= MAX_NUMBER => {
                self.pos += inside.len() + 2;
                values
            }
            _ => Vec::new(),
        }
    }

    fn table<T: Copy>(&mut self, table: &[(&str, T)]) -> Option<T> {
        let (token, value) = *table
            .iter()
            .find(|(token, _)| self.rest().starts_with(token))?;
        self.pos += token.len();
        Some(value)
    }

    fn close_of(&mut self) -> Option<&'static str> {
        [("(", ")"), ("[", "]"), ("{", "}")]
            .into_iter()
            .find(|(open, _)| self.eat(open))
            .map(|(_, close)| close)
    }

    /// The substituent words that make up an amine or a phosphine.
    pub(super) fn substituents(mut self) -> Result<Vec<Prefix>, NameError> {
        let mut prefixes = Vec::new();
        while self.pos < self.text.len() {
            if !prefixes.is_empty() {
                self.eat("-");
            }
            let Part::Prefix(prefix) = self.part(0, true)? else {
                return Err(self.unsupported());
            };
            prefixes.push(*prefix);
            if prefixes.len() > MAX_NUMBER {
                return Err(self.error(NameErrorKind::TooLarge, 0));
            }
        }
        Ok(prefixes)
    }

    /// Prefixes followed by a parent. Inside parentheses or as a substituent
    /// (`substituent`), the parent ends in `yl`.
    fn group(&mut self, depth: usize, substituent: bool) -> Result<Group, NameError> {
        let start = self.pos;
        if depth > MAX_DEPTH {
            return Err(self.error(NameErrorKind::TooLarge, start));
        }
        let mut prefixes: Vec<Prefix> = Vec::new();
        loop {
            if !prefixes.is_empty() {
                self.eat("-");
            }
            // Without a locant or brackets of its own the next word may
            // belong to the one before, hyphen or not.
            let rest = self.rest();
            let glued = !prefixes.is_empty()
                && !rest.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c))
                && !rest.starts_with("n-")
                && !rest.starts_with("n,");
            // A substituent that is only a simple prefix, as in `bis(oxo)`,
            // is not a group and is refused by the parent step.
            let mut part = self.part(depth, substituent)?;
            if let Part::Prefix(prefix) = &mut part {
                prefix.glued = glued;
            }
            let closes = self.rest().is_empty() || self.rest().starts_with([')', ']', '}']);
            match part {
                // The last `yl` word of a substituent is its own chain; what
                // came before it is attached to that chain.
                Part::Prefix(prefix) if substituent && closes => {
                    return self.substituent(prefixes, *prefix, start);
                }
                Part::Prefix(prefix) => prefixes.push(*prefix),
                Part::Parent(mut group) => {
                    // A retained parent brings prefixes of its own.
                    prefixes.append(&mut group.prefixes);
                    group.prefixes = prefixes;
                    group.span = start..self.pos;
                    return Ok(*group);
                }
            }
            if prefixes.len() > MAX_NUMBER {
                return Err(self.error(NameErrorKind::TooLarge, start));
            }
        }
    }

    fn substituent(
        &self,
        prefixes: Vec<Prefix>,
        last: Prefix,
        start: usize,
    ) -> Result<Group, NameError> {
        let refuse = || self.error(NameErrorKind::Unsupported, start);
        // A wholly enclosed word cannot be the chain; one with a linker after
        // the brackets (`(propan-2-yl)oxy`) can.
        let enclosed = self
            .text
            .get(last.span.clone())
            .is_some_and(|t| t.starts_with(['(', '[', '{']) && t.ends_with([')', ']', '}']));
        let mut group = match last.kind {
            Kind::Group(group) if last.count == 1 && !enclosed => *group,
            // `trimethylsilyl`
            Kind::Simple(Simple::Silyl) if last.count == 1 && !prefixes.is_empty() => {
                if !last.locants.is_empty() {
                    return Err(refuse());
                }
                let mut group = Group::plain(0, Core::Silicon, 1, start..self.pos);
                group.prefixes = prefixes;
                return Ok(group);
            }
            // `(dimethylamino)`: what precedes is on the nitrogen.
            Kind::Simple(Simple::Amino) if last.count == 1 && !prefixes.is_empty() => {
                if !last.locants.is_empty() {
                    return Err(refuse());
                }
                let mut group = Group::plain(0, Core::Nitrogen, 1, start..self.pos);
                group.prefixes = prefixes;
                return Ok(group);
            }
            _ => return Err(refuse()),
        };
        // `2-propyl` is the older spelling of `propan-2-yl`.
        match last.locants.values.as_slice() {
            [] if last.locants.is_empty() => {}
            [one]
                if group.core == Core::Chain
                    && group.attach == 1
                    && group.links.is_empty()
                    && group.unsaturations.is_empty() =>
            {
                group.attach = *one;
            }
            _ => return Err(self.error(NameErrorKind::Locant, start)),
        }
        if !prefixes.is_empty() {
            // `2-chloroisopropyl` mixes two numberings.
            if group.retained || !group.prefixes.is_empty() {
                return Err(refuse());
            }
            group.prefixes = prefixes;
        }
        group.span = start..self.pos;
        Ok(group)
    }

    /// Wrap a substituent word in the linkers that follow it (`...yloxy`,
    /// `...ylsulfonyl`), or in `amino` when nothing else can be meant.
    fn linked(&mut self, mut prefix: Prefix) -> Result<Prefix, NameError> {
        loop {
            let enclosed = self
                .text
                .get(prefix.span.clone())
                .is_some_and(|t| t.ends_with([')', ']', '}']));
            let Kind::Group(group) = &mut prefix.kind else {
                return Ok(prefix);
            };
            if let Some(link) = self.table(LINKS) {
                group.links.push(link);
                if group.links.len() > MAX_DEPTH {
                    return Err(self.error(NameErrorKind::TooLarge, prefix.span.start));
                }
            } else if !enclosed
                && prefix.locants.values.len() + prefix.locants.nitrogen <= 1
                && self.eat("amino")
            {
                let span = prefix.span.start..self.pos;
                let locants = core::mem::take(&mut prefix.locants);
                let mut amino = Group::plain(0, Core::Nitrogen, 1, span.clone());
                prefix.span = span.clone();
                amino.prefixes.push(prefix);
                prefix = Prefix {
                    glued: false,
                    kind: Kind::Group(Box::new(amino)),
                    count: 1,
                    locants,
                    span,
                };
            } else {
                return Ok(prefix);
            }
            prefix.span.end = self.pos;
        }
    }

    fn part(&mut self, depth: usize, substituent: bool) -> Result<Part, NameError> {
        let locants = self.locants()?;
        let start = self.pos;
        if let Some(part) = self.word(depth, substituent, &locants)? {
            return match part {
                Part::Prefix(prefix) => Ok(Part::Prefix(Box::new(self.linked(*prefix)?))),
                parent => Ok(parent),
            };
        }
        let (count, enclosed) = if let Some(n) = self.table(ENCLOSED_MULTIPLIERS) {
            (n, true)
        } else if let Some(n) = self.table(MULTIPLIERS) {
            self.eat("-");
            (n, false)
        } else {
            return Err(self.unsupported());
        };
        // `dihydroxy` is not two `hydro`.
        if !enclosed && !self.rest().starts_with("hydrox") && self.eat("hydro") {
            return Ok(Part::Prefix(Box::new(Prefix {
                glued: false,
                kind: Kind::Hydro,
                count,
                locants,
                span: start..self.pos,
            })));
        }
        // `dibenzofuran` is one fused ring, not two `benzofuran`s: without
        // brackets the multiplier is part of the ring's name.
        if !enclosed && self.rest().starts_with("benzo") && !self.rest().starts_with("benzoyl") {
            return Err(self.unsupported());
        }
        match self.word(depth, substituent, &locants)? {
            Some(Part::Prefix(mut prefix)) if prefix.count == 1 => {
                // `di` takes a bare prefix, `bis` an enclosed one; both
                // spellings are read.
                prefix.count = count;
                prefix.span = start..self.pos;
                Ok(Part::Prefix(Box::new(self.linked(*prefix)?)))
            }
            _ if enclosed => Err(self.error(NameErrorKind::Unsupported, start)),
            _ => Err(self.unsupported()),
        }
    }

    /// An enclosed substituent, a prefix or the parent at the cursor.
    fn word(
        &mut self,
        depth: usize,
        substituent: bool,
        locants: &Locants,
    ) -> Result<Option<Part>, NameError> {
        let start = self.pos;
        let prefix = |kind, span| {
            Part::Prefix(Box::new(Prefix {
                glued: false,
                kind,
                count: 1,
                locants: locants.clone(),
                span,
            }))
        };
        if let Some(close) = self.close_of() {
            let group = self.group(depth + 1, true)?;
            if !self.eat(close) {
                return Err(self.unsupported());
            }
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        if !substituent
            && depth == 0
            && let Some(parent) = self.retained_parent(locants)?
        {
            return Ok(Some(Part::Parent(Box::new(parent))));
        }
        if let Some(part) = self.named_ring(depth, substituent, locants)? {
            return Ok(Some(part));
        }
        if !locants.indicated.is_empty() && !self.rest().starts_with(['(', '[']) {
            return Err(self.error(NameErrorKind::Locant, start));
        }
        if let Some(simple) = self.table(SIMPLE) {
            return Ok(Some(prefix(Kind::Simple(simple), start..self.pos)));
        }
        if let Some(group) = self.retained_substituent() {
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        let ring = self.eat("cyclo");
        if !ring && self.eat("benz") {
            return self.after_stem(depth, substituent, locants, 6, Core::Benzene, start);
        }
        let Some(carbons) = self.table(STEMS) else {
            self.pos = start;
            return Ok(None);
        };
        if ring && carbons < 3 {
            return Err(self.error(NameErrorKind::Unsupported, start));
        }
        let core = if ring { Core::Ring } else { Core::Chain };
        // `methoxy`, `ethoxy`
        if !ring && carbons <= 4 && self.eat("oxy") {
            let mut group = Group::plain(carbons, core, 1, start..self.pos);
            group.links.push(Link::Oxy);
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        // `propanoyl`
        if !ring && self.eat("anoyl") {
            let mut group = Group::plain(carbons, core, 1, start..self.pos);
            group.links.push(Link::Acyl);
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        self.after_stem(depth, substituent, locants, carbons, core, start)
    }

    /// `pyridine`, `1H-indol-3-yl`, `2-furyl`, `morpholino` and the like.
    fn named_ring(
        &mut self,
        depth: usize,
        substituent: bool,
        locants: &Locants,
    ) -> Result<Option<Part>, NameError> {
        let start = self.pos;
        // The locants before the word, without the indicated hydrogens.
        let outer = Locants {
            indicated: Vec::new(),
            ..locants.clone()
        };
        let yl = |mut group: Group, attach: usize, locants: Locants, span: Range<usize>| {
            group.attach = attach;
            group.span = span.clone();
            Part::Prefix(Box::new(Prefix {
                glued: false,
                kind: Kind::Group(Box::new(group)),
                count: 1,
                locants,
                span,
            }))
        };
        let ring = |system: &'static RingSystem, indicated: &[usize], span: Range<usize>| {
            let mut group = Group::plain(system.numbered, Core::Named(system), 1, span);
            group.indicated = indicated.to_vec();
            group
        };
        for (word, stem, attach) in [
            ("morpholino", "morpholin", 4),
            ("piperidino", "piperidin", 1),
        ] {
            if self.eat(word)
                && let Some(system) = ring_systems::by_stem(stem)
            {
                let group = ring(system, &locants.indicated, start..self.pos);
                return Ok(Some(yl(group, attach, outer, start..self.pos)));
            }
        }
        // `2-pyridyl`: the locant before the word is the free valence.
        for &(short, stem) in ring_systems::SHORT {
            if self.rest().starts_with(short)
                && self.rest()[short.len()..].starts_with("yl")
                && let ([attach], 0, Some(system)) = (
                    outer.values.as_slice(),
                    outer.nitrogen,
                    ring_systems::by_stem(stem),
                )
            {
                let attach = *attach;
                self.pos += short.len() + 2;
                let group = ring(system, &locants.indicated, start..self.pos);
                return Ok(Some(yl(group, attach, Locants::default(), start..self.pos)));
            }
        }
        let mut outer = outer;
        let system = if self.rest().starts_with("triazol") {
            // `1,2,4-triazole`: these locants choose the ring.
            let found = ring_systems::TRIAZOLES
                .iter()
                .find(|(atoms, _)| *atoms == outer.values.as_slice());
            let Some((_, system)) = found else {
                return Err(self.unsupported());
            };
            outer = Locants::default();
            system
        } else {
            let Some(system) = ring_systems::SYSTEMS
                .iter()
                .find(|s| self.rest().starts_with(s.stem))
            else {
                return Ok(None);
            };
            system
        };
        self.pos += system.stem.len();
        let has_e = system.e && self.eat("e");
        let mut group = ring(system, &locants.indicated, start..self.pos);
        // `pyridin-2-yl`
        let mark = self.pos;
        if !has_e {
            self.eat("-");
            let free = self.locants()?;
            if self.eat("yl") {
                let ([attach], 0) = (free.values.as_slice(), free.nitrogen) else {
                    return Err(self.error(NameErrorKind::Locant, mark));
                };
                group.indicated.extend_from_slice(&free.indicated);
                return Ok(Some(yl(group, *attach, outer, start..self.pos)));
            }
            self.pos = mark;
        }
        if substituent || depth != 0 {
            return Err(self.unsupported());
        }
        group.suffix = self.suffix(if system.e { Some(has_e) } else { None })?;
        match &mut group.suffix {
            Some(suffix) => {
                group.indicated.append(&mut suffix.locants.indicated);
            }
            // `pyridin` and `indol` are not names.
            None if system.e && !has_e => return Err(self.unsupported()),
            None => {}
        }
        assign_leading(&mut group, &outer)?;
        Ok(Some(Part::Parent(Box::new(group))))
    }

    /// `phenol`, `acetic acid` and the like.
    fn retained_parent(&mut self, locants: &Locants) -> Result<Option<Group>, NameError> {
        let start = self.pos;
        let Some(&(word, carbons, retained)) = RETAINED_PARENTS
            .iter()
            .find(|(word, ..)| self.rest().starts_with(word))
        else {
            return Ok(None);
        };
        self.pos += word.len();
        let span = start..self.pos;
        if !locants.is_empty() {
            return Err(self.error(NameErrorKind::Locant, start));
        }
        let core = match retained {
            Retained::Urea => Core::Urea,
            _ if carbons == 6 => Core::Benzene,
            _ => Core::Chain,
        };
        let mut group = Group::plain(carbons, core, 1, span.clone());
        let suffix = |kind, anion, locant| Suffix {
            kind,
            anion,
            count: 1,
            locants: Locants {
                values: vec![locant],
                span: span.clone(),
                ..Locants::default()
            },
            span: span.clone(),
        };
        let mut methyl = |links: Vec<Link>| {
            let mut inner = Group::plain(1, Core::Chain, 1, span.clone());
            inner.links = links;
            group.prefixes.push(Prefix {
                glued: false,
                kind: Kind::Group(Box::new(inner)),
                count: 1,
                locants: Locants {
                    values: vec![1],
                    span: span.clone(),
                    ..Locants::default()
                },
                span: span.clone(),
            });
        };
        match retained {
            Retained::Suffix(kind, anion) => group.suffix = Some(suffix(kind, anion, 1)),
            Retained::Methyl => methyl(Vec::new()),
            Retained::Methoxy => methyl(vec![Link::Oxy]),
            Retained::Acetone => group.suffix = Some(suffix(SuffixKind::One, false, 2)),
            Retained::Urea => {}
        }
        Ok(Some(group))
    }

    /// `isopropyl`, `phenyl`, `acetyl` and the like.
    fn retained_substituent(&mut self) -> Option<Group> {
        // (word, carbons, core, links)
        const PLAIN: &[(&str, usize, Core, &[Link])] = &[
            ("phenoxy", 6, Core::Benzene, &[Link::Oxy]),
            ("phenyl", 6, Core::Benzene, &[]),
            ("benzyl", 6, Core::Benzene, &[Link::Methylene]),
            ("benzoyl", 6, Core::Benzene, &[Link::Carbonyl]),
            ("acetyl", 2, Core::Chain, &[Link::Acyl]),
            ("acetoxy", 2, Core::Chain, &[Link::Acyl, Link::Oxy]),
            ("propionyl", 3, Core::Chain, &[Link::Acyl]),
            ("butyryl", 4, Core::Chain, &[Link::Acyl]),
        ];
        let start = self.pos;
        let found = PLAIN
            .iter()
            .find(|(word, ..)| self.rest().starts_with(word));
        if let Some(&(word, carbons, core, links)) = found {
            self.pos += word.len();
            let mut group = Group::plain(carbons, core, 1, start..self.pos);
            group.links = links.to_vec();
            return Some(group);
        }
        // `carbamoyl` is a carbonyl on a nitrogen, which may carry more.
        if self.eat("carbamoyl") {
            let mut group = Group::plain(0, Core::Nitrogen, 1, start..self.pos);
            group.links.push(Link::Carbonyl);
            return Some(group);
        }
        // `formyl` and `carboxy` are one carbon with `=O`.
        for (word, simple) in [("formyl", None), ("carboxy", Some(Simple::Hydroxy))] {
            if self.eat(word) {
                let span = start..self.pos;
                let mut group = Group::plain(1, Core::Chain, 1, span.clone());
                group.links.push(Link::Acyl);
                if let Some(simple) = simple {
                    group.prefixes.push(Prefix {
                        glued: false,
                        kind: Kind::Simple(simple),
                        count: 1,
                        locants: Locants::default(),
                        span,
                    });
                }
                return Some(group);
            }
        }
        self.retained_alkyl()
    }

    /// `isopropyl`, `tert-butyl` and the like, spelled out as their chains.
    fn retained_alkyl(&mut self) -> Option<Group> {
        // (word, chain length, attach locant, methyl locants)
        const RETAINED: &[(&str, usize, usize, &[usize])] = &[
            ("isopropyl", 3, 2, &[]),
            ("isobutyl", 3, 1, &[2]),
            ("sec-butyl", 4, 2, &[]),
            ("tert-butyl", 3, 2, &[2]),
            ("tertbutyl", 3, 2, &[2]),
            ("isopentyl", 4, 1, &[3]),
            ("neopentyl", 3, 1, &[2, 2]),
            ("tert-pentyl", 4, 2, &[2]),
        ];
        let start = self.pos;
        let &(word, carbons, attach, methyls) = RETAINED
            .iter()
            .find(|(word, ..)| self.rest().starts_with(word))?;
        self.pos += word.len();
        let span = start..self.pos;
        let mut group = Group::plain(carbons, Core::Chain, attach, span.clone());
        group.retained = true;
        if !methyls.is_empty() {
            group.prefixes.push(Prefix {
                glued: false,
                kind: Kind::Group(Box::new(Group::plain(1, Core::Chain, 1, span.clone()))),
                count: methyls.len(),
                locants: Locants {
                    values: methyls.to_vec(),
                    span: span.clone(),
                    ..Locants::default()
                },
                span,
            });
        }
        Some(group)
    }

    /// The text after a stem: `yl`, or `ane`/`ene`/`yne` with an optional
    /// free valence or suffix.
    fn after_stem(
        &mut self,
        depth: usize,
        substituent: bool,
        locants: &Locants,
        carbons: usize,
        core: Core,
        start: usize,
    ) -> Result<Option<Part>, NameError> {
        let yl = |group: Group, span: Range<usize>| {
            Part::Prefix(Box::new(Prefix {
                glued: false,
                kind: Kind::Group(Box::new(group)),
                count: 1,
                locants: locants.clone(),
                span,
            }))
        };
        if core != Core::Benzene && self.eat("yl") {
            let group = Group::plain(carbons, core, 1, start..self.pos);
            return Ok(Some(yl(group, start..self.pos)));
        }
        let unsaturations = if core == Core::Benzene {
            // `benzene`, `benzenethiol`, `benzenesulfonyl`
            let has_e = self.eat("ene");
            let en = !has_e && self.eat("en");
            (has_e || en).then(|| (Vec::new(), has_e))
        } else {
            self.unsaturations()?
        };
        let Some((unsaturations, has_e)) = unsaturations else {
            // A stem followed by something else (`hexa`) is a multiplier.
            self.pos = start;
            return Ok(None);
        };
        let mut group = Group::plain(carbons, core, 1, start..self.pos);
        // `methanesulfonyl`
        for (word, link) in [("sulfonyl", Link::Sulfonyl), ("sulfinyl", Link::Sulfinyl)] {
            if unsaturations.is_empty() && self.eat(word) {
                group.links.push(link);
                group.span = start..self.pos;
                return Ok(Some(yl(group, start..self.pos)));
            }
        }
        group.unsaturations = unsaturations;
        // `propan-2-yl`, `prop-2-en-1-yl`
        let mark = self.pos;
        if !has_e && core != Core::Benzene {
            self.eat("-");
            let free = self.locants()?;
            if self.eat("yl") {
                match free.values.as_slice() {
                    [] => group.attach = 1,
                    [one] => group.attach = *one,
                    _ => return Err(self.error(NameErrorKind::Locant, mark)),
                }
                group.span = start..self.pos;
                return Ok(Some(yl(group, start..self.pos)));
            }
            self.pos = mark;
        }
        if substituent {
            return Err(self.unsupported());
        }
        if depth != 0 {
            return Err(self.unsupported());
        }
        group.suffix = self.suffix(Some(has_e))?;
        if group.suffix.is_none() && !has_e {
            return Err(self.unsupported());
        }
        assign_leading(&mut group, locants)?;
        Ok(Some(Part::Parent(Box::new(group))))
    }

    /// `an(e)`, `en(e)`, `-2-en(e)`, `a-1,3-dien(e)`, `-2-en-4-yn(e)`.
    /// The flag says whether the final `e` was written.
    fn unsaturations(&mut self) -> Result<Option<(Vec<Unsaturation>, bool)>, NameError> {
        let start = self.pos;
        if self.eat("an") {
            let has_e = self.eat("e");
            return Ok(Some((Vec::new(), has_e)));
        }
        let mut found: Vec<Unsaturation> = Vec::new();
        loop {
            let mark = self.pos;
            // `buta-1,3-diene`
            if found.is_empty() {
                self.eat("a");
            }
            self.eat("-");
            let locants = self.locants()?;
            let word = self.pos;
            let count = self.table(MULTIPLIERS).unwrap_or(1);
            let order = if self.eat("en") {
                2
            } else if self.eat("yn") {
                3
            } else {
                self.pos = mark;
                break;
            };
            found.push(Unsaturation {
                order,
                count,
                locants,
                span: word..self.pos,
            });
            if self.eat("e") {
                return Ok(Some((found, true)));
            }
            if found.len() == 2 {
                break;
            }
        }
        if found.is_empty() {
            self.pos = start;
            return Ok(None);
        }
        Ok(Some((found, false)))
    }

    /// `has_e` is `None` for a parent whose name has no `e` (`furan`).
    fn suffix(&mut self, has_e: Option<bool>) -> Result<Option<Suffix>, NameError> {
        let mark = self.pos;
        if self.rest().is_empty() {
            return Ok(None);
        }
        self.eat("-");
        let locants = self.locants()?;
        let start = self.pos;
        let mut count = 1;
        let mut found = self.suffix_word();
        if found.is_none()
            && let Some(n) = self.table(MULTIPLIERS)
        {
            count = n;
            found = self.suffix_word();
        }
        // `tetrol`, `pentol`: the multiplier's `a` is dropped before a vowel.
        if found.is_none() {
            for (word, n) in [("tetr", 4), ("pent", 5), ("hex", 6)] {
                if self.eat(word) {
                    count = n;
                    found = self.suffix_word();
                }
            }
        }
        let Some((keeps_e, kind, anion)) = found else {
            self.pos = mark;
            return Ok(None);
        };
        // The `e` stays before a multiplier or a consonant (`ethane-1,2-diol`,
        // `propanenitrile`) and is dropped before a vowel (`ethanol`).
        if has_e.is_some_and(|e| e != (count > 1 || keeps_e)) {
            return Err(self.error(NameErrorKind::Unsupported, start));
        }
        Ok(Some(Suffix {
            kind,
            anion,
            count,
            locants,
            span: start..self.pos,
        }))
    }

    fn suffix_word(&mut self) -> Option<(bool, SuffixKind, bool)> {
        for (table, anion) in [(SUFFIXES, false), (ANION_SUFFIXES, true)] {
            if let Some(&(word, keeps_e, kind)) = table
                .iter()
                .find(|(word, ..)| self.rest().starts_with(word))
            {
                self.pos += word.len();
                return Some((keeps_e, kind, anion));
            }
        }
        None
    }
}

/// Locants written before the parent (`2-butanol`, `1,3-butadiene`) belong to
/// the one suffix or unsaturation that has none of its own.
fn assign_leading(group: &mut Group, locants: &Locants) -> Result<(), NameError> {
    if locants.is_empty() {
        return Ok(());
    }
    // `2-cyclohexenol` and `2-propenol` number the double bond.
    let bare_unsaturation = group
        .unsaturations
        .iter_mut()
        .find(|u| u.locants.is_empty())
        .map(|u| &mut u.locants);
    let target = bare_unsaturation.or_else(|| {
        group
            .suffix
            .as_mut()
            .filter(|s| s.locants.is_empty())
            .map(|s| &mut s.locants)
    });
    match target {
        Some(target) => {
            *target = locants.clone();
            Ok(())
        }
        None => Err(NameError {
            kind: NameErrorKind::Locant,
            span: locants.span.clone(),
        }),
    }
}

impl Locants {
    pub(super) fn is_empty(&self) -> bool {
        self.values.is_empty()
            && self.nitrogen == 0
            && self.relative.is_none()
            && self.indicated.is_empty()
    }
}

impl Group {
    fn plain(carbons: usize, core: Core, attach: usize, span: Range<usize>) -> Self {
        Self {
            prefixes: Vec::new(),
            carbons,
            core,
            links: Vec::new(),
            retained: false,
            indicated: Vec::new(),
            unsaturations: Vec::new(),
            suffix: None,
            attach,
            span,
        }
    }
}
