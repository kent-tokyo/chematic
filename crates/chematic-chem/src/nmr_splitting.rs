//! First-order 1H splitting from a structure.
//!
//! Each signal of [`predict_nmr_shifts`](crate::predict_nmr_shifts) gets the
//! sets of hydrogens it couples to, a multiplicity and a J range per coupling.
//! Everything here comes from fixed rules on the graph: the ranges are typical
//! textbook values, not fitted ones. A signal whose pattern the first-order
//! (n+1) rule cannot describe is reported as `m`.

use chematic_core::{AtomIdx, BondOrder, CipCode, Molecule};
use chematic_perception::{apply_aromaticity, find_sssr};
use chematic_smiles::topological_equivalence_classes;

use crate::cip::{CipMode, assign_ez_bonds_with_mode};
use crate::nmr_predict::{NmrNucleus, NmrTooLarge, UnsupportedShift, predict_nmr_shifts};

/// Name and version of the splitting rules, carried in every report.
pub const NMR_SPLITTING_METHOD: &str = "rule-based-first-order-2";

/// Partners whose estimated shifts differ by less than this (ppm) make the
/// first-order rule unreliable.
const STRONG_COUPLING_PPM: f64 = 0.1;

/// What kind of coupling path joins two sets of hydrogens.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CouplingKind {
    /// Two hydrogens on one carbon that are not equivalent (terminal `=CH2`).
    Geminal,
    /// Between sp3 carbons in a chain.
    Vicinal,
    /// Between sp3 carbons of one ring.
    VicinalRing,
    /// Between an sp3 and an sp2 carbon.
    VicinalSp2,
    /// Between an aldehyde hydrogen and an sp3 carbon.
    AldehydeSp3,
    /// Between an aldehyde hydrogen and an sp2 carbon.
    AldehydeSp2,
    /// Across a double bond, hydrogens on the same side.
    AlkeneCis,
    /// Across a double bond, hydrogens on opposite sides.
    AlkeneTrans,
    /// Across a double bond of unstated geometry.
    AlkeneUnspecified,
    /// Across the single bond between two sp2 carbons.
    Diene,
    /// Ortho in a six-membered aromatic ring.
    Ortho,
    /// Ortho next to the nitrogen of a six-membered aromatic ring.
    OrthoHetero,
    /// Meta in a six-membered aromatic ring.
    Meta,
    /// Neighbours in a five-membered aromatic ring.
    AromaticFive,
}

impl CouplingKind {
    /// Stable lower-case name, used by the bindings.
    pub fn code(self) -> &'static str {
        match self {
            Self::Geminal => "geminal",
            Self::Vicinal => "vicinal",
            Self::VicinalRing => "vicinal_ring",
            Self::VicinalSp2 => "vicinal_sp2",
            Self::AldehydeSp3 => "aldehyde_sp3",
            Self::AldehydeSp2 => "aldehyde_sp2",
            Self::AlkeneCis => "alkene_cis",
            Self::AlkeneTrans => "alkene_trans",
            Self::AlkeneUnspecified => "alkene_unspecified",
            Self::Diene => "diene",
            Self::Ortho => "ortho",
            Self::OrthoHetero => "ortho_hetero",
            Self::Meta => "meta",
            Self::AromaticFive => "aromatic_five",
        }
    }

    /// Typical J range in Hz.
    pub fn j_range(self) -> (f64, f64) {
        match self {
            Self::Geminal => (0.0, 3.0),
            Self::Vicinal => (6.0, 8.0),
            Self::VicinalRing => (2.0, 13.0),
            Self::VicinalSp2 => (4.0, 8.0),
            Self::AldehydeSp3 => (1.0, 3.0),
            Self::AldehydeSp2 => (6.0, 9.0),
            Self::AlkeneCis => (6.0, 12.0),
            Self::AlkeneTrans => (12.0, 18.0),
            Self::AlkeneUnspecified => (6.0, 18.0),
            Self::Diene => (9.0, 13.0),
            Self::Ortho => (6.0, 9.0),
            Self::OrthoHetero => (4.0, 6.0),
            Self::Meta => (1.0, 3.0),
            Self::AromaticFive => (1.5, 5.5),
        }
    }
}

/// The hydrogens of one set that a signal couples to by one kind of path.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct H1Coupling {
    /// The partner carbons of one hydrogen of the signal.
    pub atoms: Vec<AtomIdx>,
    /// How many partner hydrogens each hydrogen of the signal sees.
    pub hydrogens: usize,
    pub kind: CouplingKind,
    /// Lower end of the typical range, in Hz.
    pub j_min: f64,
    /// Upper end of the typical range, in Hz.
    pub j_max: f64,
}

/// One 1H signal with its splitting.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct H1Signal {
    /// The carbons that carry the hydrogens, as in
    /// [`ShiftPrediction::atoms`](crate::ShiftPrediction::atoms).
    pub atoms: Vec<AtomIdx>,
    /// Number of hydrogens behind the signal.
    pub hydrogens: usize,
    /// Estimated shift in ppm.
    pub shift: f64,
    /// `s`, `d`, `t`, `q`, `quint`, `sext`, `sept`, a combination such as
    /// `dt`, or `m` when first-order rules do not apply.
    pub multiplicity: String,
    /// Whether the hydrogens of this CH2 group are not equivalent.
    pub diastereotopic: bool,
    pub couplings: Vec<H1Coupling>,
    /// Whether an OH, NH or SH hydrogen sits on a neighbouring atom. Such
    /// hydrogens exchange and are not counted in the splitting.
    pub exchangeable_neighbor: bool,
}

/// Result of [`predict_h1_splitting`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct H1SplittingReport {
    pub method: &'static str,
    pub signals: Vec<H1Signal>,
    /// Atoms without a shift estimate, which therefore have no signal here.
    pub unsupported: Vec<UnsupportedShift>,
}

struct Context<'a> {
    mol: &'a Molecule,
    classes: Vec<usize>,
    hydrogens: Vec<usize>,
    rings: Vec<Vec<usize>>,
    ez: Vec<(usize, usize, CipCode)>,
}

impl Context<'_> {
    fn element(&self, atom: usize) -> u8 {
        self.mol.atom(AtomIdx(atom as u32)).element.atomic_number()
    }

    fn neighbours(&self, atom: usize) -> impl Iterator<Item = (usize, BondOrder)> + '_ {
        self.mol
            .neighbors(AtomIdx(atom as u32))
            .map(|(other, bond)| (other.0 as usize, self.mol.bond(bond).order))
    }

    /// Carbon neighbours and the bond to each.
    fn carbons(&self, atom: usize) -> impl Iterator<Item = (usize, BondOrder)> + '_ {
        self.neighbours(atom).filter(|&(o, _)| self.element(o) == 6)
    }

    fn aromatic(&self, atom: usize) -> bool {
        self.mol.atom(AtomIdx(atom as u32)).aromatic
    }

    fn sp2(&self, atom: usize) -> bool {
        self.aromatic(atom) || self.neighbours(atom).any(|(_, o)| o == BondOrder::Double)
    }

    fn sp3(&self, atom: usize) -> bool {
        !self.sp2(atom) && !self.neighbours(atom).any(|(_, o)| o == BondOrder::Triple)
    }

    fn aldehyde(&self, atom: usize) -> bool {
        self.neighbours(atom)
            .any(|(o, order)| order == BondOrder::Double && self.element(o) == 8)
    }

    fn ring_with(&self, a: usize, b: usize) -> Option<&[usize]> {
        self.rings
            .iter()
            .filter(|r| r.contains(&a) && r.contains(&b))
            .min_by_key(|r| r.len())
            .map(Vec::as_slice)
    }

    /// The coupling path across the bond `a`-`b` between two carbons.
    fn vicinal(&self, a: usize, b: usize, order: BondOrder) -> Option<CouplingKind> {
        use CouplingKind::*;
        if order == BondOrder::Aromatic {
            let ring = self.ring_with(a, b)?;
            if ring.len() == 5 {
                return Some(AromaticFive);
            }
            let next_to_nitrogen = |atom: usize| {
                self.neighbours(atom)
                    .any(|(o, _)| self.element(o) == 7 && ring.contains(&o))
            };
            return Some(if next_to_nitrogen(a) || next_to_nitrogen(b) {
                OrthoHetero
            } else {
                Ortho
            });
        }
        if order == BondOrder::Double {
            let code = self
                .ez
                .iter()
                .find(|&&(x, y, _)| (x, y) == (a, b) || (y, x) == (a, b))
                .map(|e| e.2);
            return Some(match code {
                Some(CipCode::Z) => AlkeneCis,
                Some(CipCode::E) => AlkeneTrans,
                _ if self.ring_with(a, b).is_some_and(|r| r.len() <= 7) => AlkeneCis,
                _ => AlkeneUnspecified,
            });
        }
        if order == BondOrder::Triple {
            return None;
        }
        match (self.sp3(a), self.sp3(b)) {
            (true, true) if self.ring_with(a, b).is_some() => Some(VicinalRing),
            (true, true) => Some(Vicinal),
            (true, false) | (false, true) => {
                let other = if self.sp3(a) { b } else { a };
                Some(if self.aldehyde(other) {
                    AldehydeSp3
                } else {
                    VicinalSp2
                })
            }
            (false, false) if self.aldehyde(a) || self.aldehyde(b) => Some(AldehydeSp2),
            (false, false) => Some(Diene),
        }
    }

    /// Atoms two bonds from `a` within one six-membered aromatic ring.
    fn meta(&self, a: usize) -> Vec<usize> {
        let mut found = Vec::new();
        for ring in &self.rings {
            if ring.len() != 6 || !ring.iter().all(|&x| self.aromatic(x)) {
                continue;
            }
            if let Some(at) = ring.iter().position(|&x| x == a) {
                for step in [2, 4] {
                    let other = ring[(at + step) % 6];
                    if self.element(other) == 6 && !found.contains(&other) {
                        found.push(other);
                    }
                }
            }
        }
        found
    }

    /// Whether the two hydrogens of the CH2 on `a` are not equivalent.
    fn diastereotopic(&self, a: usize) -> bool {
        if self.hydrogens[a] != 2 {
            return false;
        }
        if let Some((b, _)) = self.carbons(a).find(|&(_, o)| o == BondOrder::Double) {
            // Terminal =CH2: the two groups on the other carbon differ.
            let mut groups: Vec<usize> = self
                .neighbours(b)
                .filter(|&(o, _)| o != a)
                .map(|(o, _)| self.classes[o])
                .collect();
            groups.resize(2, usize::MAX - self.hydrogens[b].min(1));
            return self.carbons(a).count() == 1 && groups[0] != groups[1];
        }
        if !self.sp3(a) {
            return false;
        }
        // Mark this carbon: the CH2 hydrogens are diastereotopic when doing so
        // leaves at least two sp3 carbons with four different groups.
        let mut marked = self.mol.clone();
        marked.set_isotope(AtomIdx(a as u32), Some(13));
        let classes = topological_equivalence_classes(&marked);
        let distinct = |mut groups: Vec<usize>| {
            groups.sort_unstable();
            let len = groups.len();
            groups.dedup();
            groups.len() == len
        };
        let mut centres = 0;
        for c in 0..self.mol.atom_count() {
            if self.element(c) != 6 || !self.sp3(c) {
                continue;
            }
            let mut groups: Vec<usize> = self.neighbours(c).map(|(o, _)| classes[o]).collect();
            // Replacing one H of the marked CH2 leaves H and D, which differ.
            let implicit = self.hydrogens[c];
            if c == a {
                groups.extend([usize::MAX, usize::MAX - 1]);
            } else if implicit == 1 {
                groups.push(usize::MAX);
            }
            if groups.len() == 4 && distinct(groups) {
                centres += 1;
            }
        }
        centres >= 2
    }
}

fn letter(count: usize) -> Option<&'static str> {
    ["d", "t", "q", "quint", "sext", "sept"]
        .get(count.checked_sub(1)?)
        .copied()
}

/// The first-order pattern of couplings given as hydrogen counts per kind,
/// largest J first.
fn pattern(counts: &[usize]) -> String {
    match counts {
        [] => Some("s".to_string()),
        [n] => letter(*n).map(str::to_string),
        _ if counts.len() <= 3 && counts.iter().all(|&n| n <= 3) => {
            counts.iter().map(|&n| letter(n)).collect()
        }
        _ => None,
    }
    .unwrap_or_else(|| "m".to_string())
}

/// Hydrogen counts, equivalence classes, rings and E/Z of `mol`.
fn context_of(mol: &Molecule) -> Context<'_> {
    let hydrogens = (0..mol.atom_count())
        .map(|i| {
            let idx = AtomIdx(i as u32);
            let explicit = mol
                .neighbors(idx)
                .filter(|&(o, _)| mol.atom(o).element.atomic_number() == 1)
                .count();
            usize::from(mol.implicit_hydrogen_count(idx)) + explicit
        })
        .collect();
    Context {
        classes: topological_equivalence_classes(mol),
        hydrogens,
        rings: find_sssr(mol)
            .rings()
            .iter()
            .map(|r| r.iter().map(|a| a.0 as usize).collect())
            .collect(),
        ez: assign_ez_bonds_with_mode(mol, CipMode::LegacyFast)
            .into_iter()
            .map(|(bond, code)| {
                let bond = mol.bond(bond);
                (bond.atom1.0 as usize, bond.atom2.0 as usize, code)
            })
            .collect(),
        mol,
    }
}

/// Adds the `count` hydrogens on atom `b` to the coupling of the same kind and
/// equivalence class, or starts a new one.
fn add_coupling(
    couplings: &mut Vec<H1Coupling>,
    classes: &[usize],
    b: usize,
    kind: CouplingKind,
    count: usize,
) {
    let (j_min, j_max) = kind.j_range();
    match couplings
        .iter_mut()
        .find(|c| c.kind == kind && classes[c.atoms[0].0 as usize] == classes[b])
    {
        Some(coupling) => {
            coupling.atoms.push(AtomIdx(b as u32));
            coupling.hydrogens += count;
        }
        None => couplings.push(H1Coupling {
            atoms: vec![AtomIdx(b as u32)],
            hydrogens: count,
            kind,
            j_min,
            j_max,
        }),
    }
}

/// The hydrogen counts that shape the pattern, largest coupling first.
///
/// Meta couplings are small and mostly unresolved in measured spectra, so they
/// are listed but do not shape the pattern, except that a hydrogen whose only
/// partner is one meta hydrogen is mostly reported as a doublet. In a
/// five-membered ring two different partners differ enough in J to stay apart.
fn splitting_counts(couplings: &[H1Coupling]) -> Vec<usize> {
    let mut counts: Vec<(CouplingKind, usize)> = Vec::new();
    for coupling in couplings.iter().filter(|c| c.kind != CouplingKind::Meta) {
        // Chain couplings to sp3 and sp2 neighbours are alike in size.
        let kind = match coupling.kind {
            CouplingKind::VicinalSp2 => CouplingKind::Vicinal,
            kind => kind,
        };
        match counts
            .iter_mut()
            .find(|c| kind != CouplingKind::AromaticFive && c.0 == kind)
        {
            Some(c) => c.1 += coupling.hydrogens,
            None => counts.push((kind, coupling.hydrogens)),
        }
    }
    if counts.is_empty() && couplings.iter().map(|c| c.hydrogens).sum::<usize>() == 1 {
        return vec![1];
    }
    counts.iter().map(|c| c.1).collect()
}

/// The first-order splitting of every 1H signal that
/// [`predict_nmr_shifts`](crate::predict_nmr_shifts) reports.
///
/// ```
/// use chematic_chem::predict_h1_splitting;
///
/// let ethanol = chematic_smiles::parse("CCO").unwrap();
/// let report = predict_h1_splitting(&ethanol).unwrap();
/// let patterns: Vec<&str> = report.signals.iter().map(|s| s.multiplicity.as_str()).collect();
/// assert_eq!(patterns, ["t", "q"]);
/// ```
pub fn predict_h1_splitting(mol: &Molecule) -> Result<H1SplittingReport, NmrTooLarge> {
    let shifts = predict_nmr_shifts(mol, NmrNucleus::Hydrogen1)?;
    let mol = apply_aromaticity(mol);
    let context = context_of(&mol);
    let shift_of = |atom: usize| {
        shifts
            .predictions
            .iter()
            .find(|p| {
                p.atoms
                    .iter()
                    .any(|a| context.classes[a.0 as usize] == context.classes[atom])
            })
            .map(|p| p.shift)
    };
    let mut diastereotopic = vec![None; mol.atom_count()];
    let mut is_diastereotopic = |atom: usize| {
        let class = context.classes[atom];
        if let Some(known) = diastereotopic[class] {
            return known;
        }
        let found = context.diastereotopic(atom);
        diastereotopic[class] = Some(found);
        found
    };

    let mut signals = Vec::new();
    for prediction in &shifts.predictions {
        let a = prediction.atoms[0].0 as usize;
        let own = context.classes[a];
        let own_diastereotopic = is_diastereotopic(a);
        let mut unresolved = own_diastereotopic;
        let mut couplings: Vec<H1Coupling> = Vec::new();
        let mut ring_partners = 0;
        let terminal_alkene =
            context.hydrogens[a] == 2 && context.carbons(a).any(|(_, o)| o == BondOrder::Double);
        if terminal_alkene && own_diastereotopic {
            add_coupling(
                &mut couplings,
                &context.classes,
                a,
                CouplingKind::Geminal,
                1,
            );
        }
        let mut partners: Vec<(usize, CouplingKind)> = context
            .carbons(a)
            .filter_map(|(b, order)| Some((b, context.vicinal(a, b, order)?)))
            .collect();
        partners.extend(context.meta(a).into_iter().map(|b| (b, CouplingKind::Meta)));
        for (b, kind) in partners {
            if context.hydrogens[b] == 0 || context.classes[b] == own {
                continue;
            }
            add_coupling(
                &mut couplings,
                &context.classes,
                b,
                kind,
                context.hydrogens[b],
            );
            ring_partners += usize::from(kind == CouplingKind::VicinalRing);
            unresolved |= is_diastereotopic(b)
                || shift_of(b).is_some_and(|s| (s - prediction.shift).abs() < STRONG_COUPLING_PPM);
        }
        unresolved |= ring_partners >= 2;

        couplings.sort_by(|x, y| {
            (y.j_min + y.j_max)
                .total_cmp(&(x.j_min + x.j_max))
                .then_with(|| x.kind.code().cmp(y.kind.code()))
        });
        let multiplicity = if unresolved {
            "m".to_string()
        } else {
            pattern(&splitting_counts(&couplings))
        };
        let exchangeable_neighbor = context
            .neighbours(a)
            .any(|(o, _)| matches!(context.element(o), 7 | 8 | 16) && context.hydrogens[o] > 0);
        signals.push(H1Signal {
            atoms: prediction.atoms.clone(),
            hydrogens: prediction.nuclei,
            shift: prediction.shift,
            multiplicity,
            diastereotopic: own_diastereotopic,
            couplings,
            exchangeable_neighbor,
        });
    }
    Ok(H1SplittingReport {
        method: NMR_SPLITTING_METHOD,
        signals,
        unsupported: shifts.unsupported,
    })
}

#[cfg(test)]
#[path = "nmr_splitting_tests.rs"]
mod tests;
