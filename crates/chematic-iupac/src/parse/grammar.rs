//! Text to a tree of parts: locants, prefixes, one parent and its suffix.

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
}

/// Suffix spellings and whether the hydrocarbon keeps its `e` before them.
const SUFFIXES: &[(&str, bool, SuffixKind)] = &[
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
    pub(super) count: usize,
    pub(super) locants: Locants,
    pub(super) span: Range<usize>,
}

/// A parent chain or ring with everything attached to it. A substituent is a
/// group whose `attach` is the locant of its free valence.
#[derive(Debug)]
pub(super) struct Group {
    pub(super) prefixes: Vec<Prefix>,
    pub(super) carbons: usize,
    pub(super) ring: bool,
    pub(super) unsaturations: Vec<Unsaturation>,
    pub(super) suffix: Option<Suffix>,
    pub(super) attach: usize,
    pub(super) span: Range<usize>,
}

#[derive(Debug)]
pub(super) enum Kind {
    Simple(Simple),
    Group(Box<Group>),
}

#[derive(Debug)]
pub(super) struct Prefix {
    pub(super) kind: Kind,
    pub(super) count: usize,
    pub(super) locants: Locants,
    pub(super) span: Range<usize>,
}

/// What one step inside a group read.
enum Part {
    Prefix(Prefix),
    Parent(Group),
}

pub(super) struct Parser<'a> {
    text: &'a str,
    pos: usize,
}

impl<'a> Parser<'a> {
    pub(super) fn new(text: &'a str) -> Self {
        Self { text, pos: 0 }
    }

    /// The whole name.
    pub(super) fn name(mut self) -> Result<Group, NameError> {
        let group = self.group(0, false)?;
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

    /// `1,2,3-`, or nothing.
    fn locants(&mut self) -> Result<Locants, NameError> {
        let start = self.pos;
        let mut values = Vec::new();
        while self.rest().starts_with(|c: char| c.is_ascii_digit()) {
            let mut value = 0;
            while let Some(d) = self.rest().chars().next().and_then(|c| c.to_digit(10)) {
                value = value * 10 + d as usize;
                self.pos += 1;
                if value > MAX_NUMBER {
                    return Err(self.error(NameErrorKind::Locant, start));
                }
            }
            values.push(value);
            if !self.eat(",") {
                if !self.eat("-") {
                    return Err(self.error(NameErrorKind::Locant, start));
                }
                break;
            }
            if values.len() > MAX_NUMBER {
                return Err(self.error(NameErrorKind::TooLarge, start));
            }
        }
        Ok(Locants {
            values,
            span: start..self.pos,
        })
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
            // A substituent that is only a simple prefix, as in `bis(oxo)`,
            // is not a group and is refused by the parent step.
            let part = self.part(depth, substituent)?;
            let closes = self.rest().starts_with([')', ']', '}']);
            match part {
                // The last `yl` word inside parentheses is the substituent's
                // own chain; what came before it is attached to that chain.
                Part::Prefix(prefix) if substituent && closes => {
                    return self.substituent(prefixes, prefix, start);
                }
                Part::Prefix(prefix) => prefixes.push(prefix),
                Part::Parent(mut group) => {
                    group.prefixes = prefixes;
                    group.span = start..self.pos;
                    return Ok(group);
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
        let enclosed = self
            .text
            .get(last.span.clone())
            .is_some_and(|t| t.starts_with(['(', '[', '{']));
        let mut group = match last.kind {
            Kind::Group(group) if last.count == 1 && !enclosed => *group,
            _ => return Err(refuse()),
        };
        // `2-propyl` is the older spelling of `propan-2-yl`.
        match last.locants.values.as_slice() {
            [] => {}
            [one] if group.attach == 1 && group.unsaturations.is_empty() => group.attach = *one,
            _ => return Err(self.error(NameErrorKind::Locant, start)),
        }
        if !prefixes.is_empty() {
            // `2-chloroisopropyl` mixes two numberings.
            if !group.prefixes.is_empty() {
                return Err(refuse());
            }
            group.prefixes = prefixes;
        }
        group.span = start..self.pos;
        Ok(group)
    }

    fn part(&mut self, depth: usize, substituent: bool) -> Result<Part, NameError> {
        let locants = self.locants()?;
        let start = self.pos;
        if let Some(part) = self.word(depth, substituent, &locants)? {
            return Ok(part);
        }
        let (count, enclosed) = if let Some(n) = self.table(ENCLOSED_MULTIPLIERS) {
            (n, true)
        } else if let Some(n) = self.table(MULTIPLIERS) {
            self.eat("-");
            (n, false)
        } else {
            return Err(self.unsupported());
        };
        match self.word(depth, substituent, &locants)? {
            Some(Part::Prefix(mut prefix)) if prefix.count == 1 => {
                // `di` takes a bare prefix, `bis` an enclosed one; both
                // spellings are read.
                prefix.count = count;
                prefix.span = start..self.pos;
                Ok(Part::Prefix(prefix))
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
            Part::Prefix(Prefix {
                kind,
                count: 1,
                locants: locants.clone(),
                span,
            })
        };
        if let Some(close) = self.close_of() {
            let group = self.group(depth + 1, true)?;
            if !self.eat(close) {
                return Err(self.unsupported());
            }
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        if let Some(simple) = self.table(SIMPLE) {
            return Ok(Some(prefix(Kind::Simple(simple), start..self.pos)));
        }
        if let Some(group) = self.retained_alkyl() {
            return Ok(Some(prefix(Kind::Group(Box::new(group)), start..self.pos)));
        }
        let ring = self.eat("cyclo");
        let Some(carbons) = self.table(STEMS) else {
            self.pos = start;
            return Ok(None);
        };
        if ring && carbons < 3 {
            return Err(self.error(NameErrorKind::Unsupported, start));
        }
        self.after_stem(depth, substituent, locants, carbons, ring, start)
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
        let mut group = Group::plain(carbons, false, attach, span.clone());
        if !methyls.is_empty() {
            group.prefixes.push(Prefix {
                kind: Kind::Group(Box::new(Group::plain(1, false, 1, span.clone()))),
                count: methyls.len(),
                locants: Locants {
                    values: methyls.to_vec(),
                    span: span.clone(),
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
        ring: bool,
        start: usize,
    ) -> Result<Option<Part>, NameError> {
        let yl = |group: Group, span: Range<usize>| {
            Part::Prefix(Prefix {
                kind: Kind::Group(Box::new(group)),
                count: 1,
                locants: locants.clone(),
                span,
            })
        };
        if self.eat("yl") {
            let group = Group::plain(carbons, ring, 1, start..self.pos);
            return Ok(Some(yl(group, start..self.pos)));
        }
        let unsaturations = self.unsaturations()?;
        let Some((unsaturations, has_e)) = unsaturations else {
            // A stem followed by something else (`hexa`) is a multiplier.
            self.pos = start;
            return Ok(None);
        };
        let mut group = Group::plain(carbons, ring, 1, start..self.pos);
        group.unsaturations = unsaturations;
        // `propan-2-yl`, `prop-2-en-1-yl`
        let mark = self.pos;
        if !has_e {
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
        group.suffix = self.suffix(has_e)?;
        if group.suffix.is_none() && !has_e {
            return Err(self.unsupported());
        }
        assign_leading(&mut group, locants)?;
        Ok(Some(Part::Parent(group)))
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

    fn suffix(&mut self, has_e: bool) -> Result<Option<Suffix>, NameError> {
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
        let Some((keeps_e, kind)) = found else {
            self.pos = mark;
            return Ok(None);
        };
        // The `e` stays before a multiplier or a consonant (`ethane-1,2-diol`,
        // `propanenitrile`) and is dropped before a vowel (`ethanol`).
        if has_e != (count > 1 || keeps_e) {
            return Err(self.error(NameErrorKind::Unsupported, start));
        }
        Ok(Some(Suffix {
            kind,
            count,
            locants,
            span: start..self.pos,
        }))
    }

    fn suffix_word(&mut self) -> Option<(bool, SuffixKind)> {
        let &(word, keeps_e, kind) = SUFFIXES
            .iter()
            .find(|(word, ..)| self.rest().starts_with(word))?;
        self.pos += word.len();
        Some((keeps_e, kind))
    }
}

/// Locants written before the parent (`2-butanol`, `1,3-butadiene`) belong to
/// the one suffix or unsaturation that has none of its own.
fn assign_leading(group: &mut Group, locants: &Locants) -> Result<(), NameError> {
    if locants.values.is_empty() {
        return Ok(());
    }
    let bare_suffix = group
        .suffix
        .as_mut()
        .filter(|s| s.locants.values.is_empty())
        .map(|s| &mut s.locants);
    let target = bare_suffix.or_else(|| {
        group
            .unsaturations
            .iter_mut()
            .find(|u| u.locants.values.is_empty())
            .map(|u| &mut u.locants)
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

impl Group {
    fn plain(carbons: usize, ring: bool, attach: usize, span: Range<usize>) -> Self {
        Self {
            prefixes: Vec::new(),
            carbons,
            ring,
            unsaturations: Vec::new(),
            suffix: None,
            attach,
            span,
        }
    }
}
