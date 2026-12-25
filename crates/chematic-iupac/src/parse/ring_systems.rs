//! Named ring systems that take locants, and the placing of their double
//! bonds.
//!
//! A system lists its atoms with the numbered positions first (atom `i` is
//! locant `i + 1`), then the unnumbered fusion atoms, and its bonds. Double
//! bonds are not listed: they are placed once every substituent is on.

use super::graph::Graph;
use super::{NameError, NameErrorKind};
use core::ops::Range;

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const S: u8 = 16;

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct RingSystem {
    /// The name without a final `e`.
    pub(crate) stem: &'static str,
    /// Whether the full name ends in `e` (`pyridine`, but `furan`).
    pub(crate) e: bool,
    pub(crate) elements: &'static [u8],
    /// How many leading atoms have a locant.
    pub(crate) numbered: usize,
    bonds: &'static [(u8, u8)],
    pub(crate) saturated: bool,
    /// Locant that takes the hydrogen when a name leaves it unsaid.
    default_h: Option<usize>,
}

macro_rules! system {
    ($stem:literal, $e:literal, $elements:expr, $numbered:literal, $bonds:expr, $saturated:literal, $h:expr) => {
        RingSystem {
            stem: $stem,
            e: $e,
            elements: $elements,
            numbered: $numbered,
            bonds: $bonds,
            saturated: $saturated,
            default_h: $h,
        }
    };
}

const R3: &[(u8, u8)] = &[(0, 1), (1, 2), (2, 0)];
const R4: &[(u8, u8)] = &[(0, 1), (1, 2), (2, 3), (3, 0)];
const R5: &[(u8, u8)] = &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)];
const R6: &[(u8, u8)] = &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)];
const R7: &[(u8, u8)] = &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 0)];
/// 1, 2, 3, then 4-7, then 3a (atom 7) and 7a (atom 8).
const R65: &[(u8, u8)] = &[
    (0, 1),
    (1, 2),
    (2, 7),
    (7, 3),
    (3, 4),
    (4, 5),
    (5, 6),
    (6, 8),
    (8, 0),
    (7, 8),
];
/// 1-4, then 5-8, then 4a (atom 8) and 8a (atom 9).
const R66: &[(u8, u8)] = &[
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 8),
    (8, 4),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 9),
    (9, 0),
    (8, 9),
];
/// Purine has a number for every atom.
const PURINE: &[(u8, u8)] = &[
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 4),
    (4, 5),
    (5, 0),
    (4, 6),
    (6, 7),
    (7, 8),
    (8, 3),
];

/// Longer stems come before their own beginnings.
pub(crate) const SYSTEMS: &[RingSystem] = &[
    system!(
        "thiomorpholin",
        true,
        &[S, C, C, N, C, C],
        6,
        R6,
        true,
        None
    ),
    system!("morpholin", true, &[O, C, C, N, C, C], 6, R6, true, None),
    system!("piperazin", true, &[N, C, C, N, C, C], 6, R6, true, None),
    system!("piperidin", true, &[N, C, C, C, C, C], 6, R6, true, None),
    system!("pyrrolidin", true, &[N, C, C, C, C], 5, R5, true, None),
    system!("azetidin", true, &[N, C, C, C], 4, R4, true, None),
    system!("azepan", true, &[N, C, C, C, C, C, C], 7, R7, true, None),
    system!("oxiran", true, &[O, C, C], 3, R3, true, None),
    system!("oxetan", true, &[O, C, C, C], 4, R4, true, None),
    system!("oxolan", true, &[O, C, C, C, C], 5, R5, true, None),
    system!("oxan", true, &[O, C, C, C, C, C], 6, R6, true, None),
    system!("pyridazin", true, &[N, N, C, C, C, C], 6, R6, false, None),
    system!("pyridin", true, &[N, C, C, C, C, C], 6, R6, false, None),
    system!("pyrimidin", true, &[N, C, N, C, C, C], 6, R6, false, None),
    system!("pyrazin", true, &[N, C, C, N, C, C], 6, R6, false, None),
    system!("pyrazol", true, &[N, N, C, C, C], 5, R5, false, Some(1)),
    system!("pyrrol", true, &[N, C, C, C, C], 5, R5, false, Some(1)),
    system!("furan", false, &[O, C, C, C, C], 5, R5, false, None),
    system!("thiophen", true, &[S, C, C, C, C], 5, R5, false, None),
    system!("imidazol", true, &[N, C, N, C, C], 5, R5, false, Some(1)),
    system!("isoxazol", true, &[O, N, C, C, C], 5, R5, false, None),
    system!("oxazol", true, &[O, C, N, C, C], 5, R5, false, None),
    system!("isothiazol", true, &[S, N, C, C, C], 5, R5, false, None),
    system!("thiazol", true, &[S, C, N, C, C], 5, R5, false, None),
    system!("tetrazol", true, &[N, N, N, N, C], 5, R5, false, None),
    system!(
        "isoindol",
        true,
        &[C, N, C, C, C, C, C, C, C],
        7,
        R65,
        false,
        None
    ),
    system!(
        "indazol",
        true,
        &[N, N, C, C, C, C, C, C, C],
        7,
        R65,
        false,
        Some(1)
    ),
    system!(
        "indol",
        true,
        &[N, C, C, C, C, C, C, C, C],
        7,
        R65,
        false,
        Some(1)
    ),
    system!(
        "benzimidazol",
        true,
        &[N, C, N, C, C, C, C, C, C],
        7,
        R65,
        false,
        Some(1)
    ),
    system!(
        "benzofuran",
        false,
        &[O, C, C, C, C, C, C, C, C],
        7,
        R65,
        false,
        None
    ),
    system!(
        "benzothiophen",
        true,
        &[S, C, C, C, C, C, C, C, C],
        7,
        R65,
        false,
        None
    ),
    system!(
        "benzoxazol",
        true,
        &[O, C, N, C, C, C, C, C, C],
        7,
        R65,
        false,
        None
    ),
    system!(
        "benzothiazol",
        true,
        &[S, C, N, C, C, C, C, C, C],
        7,
        R65,
        false,
        None
    ),
    system!(
        "isoquinolin",
        true,
        &[C, N, C, C, C, C, C, C, C, C],
        8,
        R66,
        false,
        None
    ),
    system!(
        "quinazolin",
        true,
        &[N, C, N, C, C, C, C, C, C, C],
        8,
        R66,
        false,
        None
    ),
    system!(
        "quinoxalin",
        true,
        &[N, C, C, N, C, C, C, C, C, C],
        8,
        R66,
        false,
        None
    ),
    system!(
        "quinolin",
        true,
        &[N, C, C, C, C, C, C, C, C, C],
        8,
        R66,
        false,
        None
    ),
    system!(
        "naphthalen",
        true,
        &[C, C, C, C, C, C, C, C, C, C],
        8,
        R66,
        false,
        None
    ),
    system!(
        "purin",
        true,
        &[N, C, N, C, C, C, N, C, N],
        9,
        PURINE,
        false,
        None
    ),
];

/// The two triazoles, chosen by the locants before `triazole`.
pub(crate) const TRIAZOLES: &[(&[usize], RingSystem)] = &[
    (
        &[1, 2, 3],
        system!("triazol", true, &[N, N, N, C, C], 5, R5, false, None),
    ),
    (
        &[1, 2, 4],
        system!("triazol", true, &[N, N, C, N, C], 5, R5, false, None),
    ),
];

/// Short forms read only before `yl` (`2-pyridyl`).
pub(super) const SHORT: &[(&str, &str)] = &[
    ("pyrid", "pyridin"),
    ("fur", "furan"),
    ("thien", "thiophen"),
    ("naphth", "naphthalen"),
];

pub(super) fn by_stem(stem: &str) -> Option<&'static RingSystem> {
    SYSTEMS.iter().find(|s| s.stem == stem)
}

/// What the name says about saturation, besides what is on the atoms.
pub(super) struct Saturation<'a> {
    /// Atoms written with an indicated hydrogen (`1H`).
    pub(super) indicated: &'a [usize],
    /// Atoms named by `hydro` prefixes.
    pub(super) hydro: &'a [usize],
    /// `hydro` prefixes without locants: they must cover every position.
    pub(super) hydro_all: usize,
    /// The atom whose free valence is still to be used.
    pub(super) reserved: Option<usize>,
}

/// Pair up `open` atoms along `bonds`, or `None` if one is left over.
fn matching(open: &mut [bool], bonds: &[(usize, usize)]) -> Option<Vec<(usize, usize)>> {
    let Some(first) = open.iter().position(|&o| o) else {
        return Some(Vec::new());
    };
    open[first] = false;
    for &(a, b) in bonds {
        let other = match (a == first, b == first) {
            (true, _) => b,
            (_, true) => a,
            _ => continue,
        };
        if open[other] {
            open[other] = false;
            let rest = matching(open, bonds);
            open[other] = true;
            if let Some(mut pairs) = rest {
                open[first] = true;
                pairs.push((first, other));
                return Some(pairs);
            }
        }
    }
    open[first] = true;
    None
}

impl RingSystem {
    pub(crate) fn bonds(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.bonds
            .iter()
            .map(|&(a, b)| (usize::from(a), usize::from(b)))
    }

    /// Whether nitrogens drawn with a double bond could carry the hydrogen
    /// instead (`3-pyrazolone`), so that the name fits more than one tautomer.
    fn other_tautomer(
        &self,
        paired: &[bool],
        could_hold: &[bool],
        bonds: &[(usize, usize)],
    ) -> bool {
        let bare: Vec<usize> = (0..paired.len())
            .filter(|&i| paired[i] && self.elements[i] == N && could_hold[i])
            .collect();
        (1..(1usize << bare.len())).any(|subset| {
            let mut rest = paired.to_vec();
            for (bit, &i) in bare.iter().enumerate() {
                rest[i] = subset & (1 << bit) == 0;
            }
            matching(&mut rest, bonds).is_some()
        })
    }

    /// Aromatic only with every carbon in the ring paired and 4n+2 electrons,
    /// the unpaired heteroatoms giving two each.
    fn is_huckel(&self, paired: &[bool], hydrogen: &[usize]) -> bool {
        let electrons: usize = paired
            .iter()
            .enumerate()
            .map(|(i, &p)| match (p, self.elements[i]) {
                (true, _) => 1,
                (false, C) => 0,
                (false, _) => 2,
            })
            .sum();
        !self.saturated
            && (0..paired.len()).all(|i| paired[i] || self.elements[i] != C)
            && electrons % 4 == 2
            && hydrogen.iter().all(|&i| self.elements[i] == N)
    }

    /// A fusion atom that took a substituent is not named by these rules.
    fn fusion_atom_substituted(&self, graph: &Graph, atoms: &[usize]) -> bool {
        (0..atoms.len()).any(|i| {
            self.elements[i] == C
                && self.bonds().filter(|&(a, b)| a == i || b == i).count() == 3
                && graph.free(atoms[i]) == 0
        })
    }

    /// The atoms that still need a double bond.
    fn open_atoms(
        &self,
        graph: &Graph,
        atoms: &[usize],
        saturation: &Saturation<'_>,
        exocyclic: &[bool],
    ) -> Vec<bool> {
        (0..atoms.len())
            .map(|i| {
                !self.saturated
                    && !matches!(self.elements[i], O | S)
                    && !exocyclic[i]
                    && !saturation.indicated.contains(&i)
                    && !saturation.hydro.contains(&i)
                    && graph.free(atoms[i]) > u8::from(saturation.reserved == Some(atoms[i]))
            })
            .collect()
    }

    /// Place the double bonds of the ring whose atoms are `atoms` in `graph`.
    /// The ring is written aromatic when the name asks for nothing else.
    pub(super) fn finish(
        &self,
        graph: &mut Graph,
        atoms: &[usize],
        saturation: &Saturation<'_>,
        span: &Range<usize>,
    ) -> Result<(), NameError> {
        let ambiguous = || NameError {
            kind: NameErrorKind::Ambiguous,
            span: span.clone(),
        };
        let bonds: Vec<(usize, usize)> = self.bonds().collect();
        let n = atoms.len();
        let room = |i: usize| {
            let used = u8::from(saturation.reserved == Some(atoms[i]));
            graph.free(atoms[i]).saturating_sub(used)
        };
        let exocyclic: Vec<bool> = atoms.iter().map(|&a| graph.has_double(a)).collect();
        let mut open = self.open_atoms(graph, atoms, saturation, &exocyclic);
        if saturation.hydro_all > 0 {
            if open.iter().filter(|&&o| o).count() != saturation.hydro_all {
                return Err(ambiguous());
            }
            open.fill(false);
        }
        let mut hydrogen: Vec<usize> = saturation.indicated.to_vec();
        let mut pairs = matching(&mut open, &bonds);
        if pairs.is_none()
            && saturation.indicated.is_empty()
            && let Some(position) = self.default_h
            && open[position - 1]
        {
            open[position - 1] = false;
            hydrogen.push(position - 1);
            pairs = matching(&mut open, &bonds);
        }
        let Some(pairs) = pairs else {
            return Err(ambiguous());
        };
        let mut paired = vec![false; n];
        for &(a, b) in &pairs {
            paired[a] = true;
            paired[b] = true;
        }
        let could_hold: Vec<bool> = (0..n).map(|i| room(i) > 0).collect();
        if exocyclic.contains(&true)
            && saturation.indicated.is_empty()
            && saturation.hydro.is_empty()
            && self.other_tautomer(&paired, &could_hold, &bonds)
        {
            return Err(ambiguous());
        }
        if self.fusion_atom_substituted(graph, atoms) {
            return Err(ambiguous());
        }
        let aromatic = saturation.hydro.is_empty()
            && saturation.hydro_all == 0
            && !exocyclic.contains(&true)
            && self.is_huckel(&paired, &hydrogen);
        if aromatic {
            let with_hydrogen: Vec<usize> = hydrogen
                .iter()
                .filter(|&&i| room(i) > 0)
                .map(|&i| atoms[i])
                .collect();
            for &(a, b) in &bonds {
                graph.make_aromatic(atoms[a], atoms[b]);
            }
            for atom in with_hydrogen {
                graph.set_hydrogens(atom, 1);
            }
        } else {
            for (a, b) in pairs {
                graph.bond(atoms[a], atoms[b], 1, span)?;
            }
        }
        Ok(())
    }
}
