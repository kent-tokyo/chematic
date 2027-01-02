//! General resonance enumeration over conjugated systems.
//!
//! A port of the enumeration in RDKit's `ResonanceMolSupplier`
//! (`Code/GraphMol/Resonance.cpp`, Release_2026_09_3; Copyright (C) 2015
//! Paolo Tosco, BSD-3-Clause). Each conjugated system is enumerated on its
//! own: bond orders are placed by back-tracking, lone pairs are distributed,
//! and the drawings are ranked by unsatisfied octets, formal charges and
//! their placement. Complete structures are combinations of one drawing per
//! system and are built only when asked for.

use std::collections::{HashMap, HashSet, VecDeque};

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule, implicit_hcount};

/// What to enumerate. The defaults are those of `ResonanceMolSupplier`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResonanceOptions {
    /// Also keep drawings in which an atom lacks an octet.
    pub allow_incomplete_octets: bool,
    /// Also keep drawings with both positive and negative charges beyond the
    /// minimum.
    pub allow_charge_separation: bool,
    /// Keep Kekulé drawings that differ only in where double bonds sit.
    pub kekule_all: bool,
    /// Allow cations left of nitrogen. Implies the first two options.
    pub unconstrained_cations: bool,
    /// Allow anions left of nitrogen. Implies charge separation.
    pub unconstrained_anions: bool,
    /// Largest number of structures returned (1..=1_000_000).
    pub max_structures: usize,
    /// Largest number of search steps over all conjugated systems.
    pub max_steps: usize,
}

impl Default for ResonanceOptions {
    fn default() -> Self {
        Self {
            allow_incomplete_octets: false,
            allow_charge_separation: false,
            kekule_all: false,
            unconstrained_cations: false,
            unconstrained_anions: false,
            max_structures: 1000,
            max_steps: 20_000_000,
        }
    }
}

/// Whether the enumeration is complete.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResonanceStatus {
    Complete,
    /// More structures exist than `max_structures`.
    StructureLimit,
    /// The search stopped at `max_steps`; some drawings may be missing.
    StepLimit,
}

/// An input that cannot be enumerated.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ResonanceError {
    InvalidLimit {
        field: &'static str,
        value: usize,
    },
    EmptyMolecule,
    QueryAtom {
        atom: AtomIdx,
    },
    QueryBond {
        bond: BondIdx,
    },
    /// The aromatic system has no Kekulé structure.
    NotKekulizable,
    /// A conjugated system is too large to distribute its lone pairs.
    SystemTooLarge {
        atoms: usize,
    },
}

impl std::fmt::Display for ResonanceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidLimit { field, value } => write!(f, "invalid {field}: {value}"),
            Self::EmptyMolecule => write!(f, "resonance requires a non-empty molecule"),
            Self::QueryAtom { atom } => write!(f, "query atom {} is not supported", atom.0),
            Self::QueryBond { bond } => write!(f, "query bond {} is not supported", bond.0),
            Self::NotKekulizable => write!(f, "the molecule has no Kekulé structure"),
            Self::SystemTooLarge { atoms } => {
                write!(f, "conjugated system with {atoms} atoms is too large")
            }
        }
    }
}

impl std::error::Error for ResonanceError {}

const LAST_BOND: u8 = 1;
const DEFINITIVE: u8 = 2;
const STACKED: u8 = 4;
const HAS_MULTIPLE: u8 = 8;

const HAVE_CATION_RIGHT_OF_N: u8 = 1;
const HAVE_CATION: u8 = 2;
const HAVE_ANION: u8 = 4;

#[derive(Clone, Copy)]
struct AtomE {
    /// Non-bonded electrons.
    nb: u8,
    /// Total valence (starts as total degree).
    tv: u8,
    fc: i8,
    flags: u8,
}

impl AtomE {
    fn needed(&self) -> u32 {
        8u32.wrapping_sub(2 * u32::from(self.tv) + u32::from(self.nb))
    }
    fn has_octet(&self) -> bool {
        u32::from(self.nb) + 2 * u32::from(self.tv) == 8
    }
}

#[derive(Clone, Copy)]
struct BondE {
    order: u8,
    definitive: bool,
}

#[derive(Clone)]
struct Candidate {
    atoms: Vec<AtomE>,
    bonds: Vec<BondE>,
    current: u32,
    allowed_left: i32,
    flags: u8,
    stack: Vec<usize>,
}

/// One conjugated system, with local atom and bond numbering that keeps the
/// molecule's order.
struct System {
    /// Molecule atom index of each local atom.
    atoms: Vec<usize>,
    /// Bond-creation rank (RDKit bond index) of each local bond.
    bond_rank: Vec<usize>,
    bonds: Vec<BondIdx>,
    ends: Vec<[usize; 2]>,
    /// `(neighbor, bond)` of each local atom within the system, in bond
    /// creation order.
    adjacency: Vec<Vec<(usize, usize)>>,
    oe: Vec<u32>,
    z: Vec<u8>,
    aromatic: Vec<bool>,
    /// Topological distance between local atoms in the molecule.
    distance: Vec<Vec<u32>>,
    total_charge: i32,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct Metrics {
    abs_charges: u32,
    same_sign_distance: u32,
    opposite_sign_distance: u32,
    missing: u32,
    weighted_charges: i64,
}

struct Drawing {
    charges: Vec<i8>,
    orders: Vec<u8>,
    metrics: Metrics,
    sum_charge_indices: usize,
    sum_multiple_bond_indices: usize,
    flags: u8,
}

#[derive(Default)]
struct Stats {
    seen: bool,
    no_cation_right_of_n: bool,
    no_charge_separation: bool,
    min_missing: u32,
}

/// `(tv, nb)` of each atom, plus bond orders when Kekulé forms are distinct.
type Fingerprint = Vec<u8>;

#[derive(Default)]
struct Store {
    drawings: Vec<(Fingerprint, Drawing)>,
    keys: HashSet<Fingerprint>,
    degeneracy: HashMap<Metrics, usize>,
    stats: Stats,
}

/// Allen electronegativity × 1000 by atomic number.
const ELECTRONEGATIVITY: [u16; 89] = [
    1000, 2300, 4160, 912, 1576, 2051, 2544, 3066, 3610, 4193, 4789, 869, 1293, 1613, 1916, 2253,
    2589, 2869, 3242, 734, 1034, 1190, 1380, 1530, 1650, 1750, 1800, 1840, 1880, 1850, 1590, 1756,
    1994, 2211, 2434, 2685, 2966, 706, 963, 1120, 1320, 1410, 1470, 1510, 1540, 1560, 1590, 1870,
    1520, 1656, 1824, 1984, 2158, 2359, 2582, 659, 881, 1000, 1000, 1000, 1000, 1000, 1000, 1000,
    1000, 1000, 1000, 1000, 1000, 1000, 1000, 1090, 1160, 1340, 1470, 1600, 1650, 1680, 1720, 1920,
    1760, 1789, 1854, 2010, 2190, 2390, 2600, 670, 890,
];

/// RDKit `PeriodicTable::getNouterElecs`.
fn outer_electrons(z: u8) -> u32 {
    let z = u32::from(z);
    match z {
        0 => 0,
        1 | 2 => z,
        3..=10 => z - 2,
        11..=18 => z - 10,
        19..=30 => z - 18,
        31..=36 => z - 28,
        37..=48 => z - 36,
        49..=54 => z - 46,
        55 | 56 => z - 54,
        57..=71 => 3,
        72..=80 => z - 68,
        81..=86 => z - 78,
        87 | 88 => z - 86,
        89..=103 => 3,
        _ => z.saturating_sub(100),
    }
}

impl System {
    /// `findAllowedBonds`' two bits per order: may take it, and needs a charge.
    fn can_add(&self, c: &Candidate, atom: usize, order: u32, options: &ResonanceOptions) -> u8 {
        let a = c.atoms[atom];
        let mut can = u8::from(a.flags & DEFINITIVE == 0 && u32::from(a.tv) <= 5 - order);
        if can == 0 || a.flags & LAST_BOND == 0 {
            return can;
        }
        let oe = self.oe[atom];
        let right_of_c = u32::from(oe > 4);
        let increment = if right_of_c == 1 {
            u32::from(!self.neighbor_charged(c, atom, order, 4))
        } else {
            let charged = self.neighbor_charged(c, atom, order, 0);
            u32::from(
                (!charged && !(c.allowed_left == 0 && self.total_charge != 0))
                    || (charged && order == 3 && oe < 5),
            )
        };
        let electrons = oe + u32::from(a.tv) + order - 1;
        can = u8::from(electrons + increment + right_of_c >= 8);
        if can != 0 && electrons < 8 {
            if self.total_charge != 0
                || options.unconstrained_cations
                || options.unconstrained_anions
                || right_of_c == 1
            {
                can |= 2;
            } else {
                can = 0;
            }
        }
        can
    }

    fn neighbor_charged(&self, c: &Candidate, atom: usize, order: u32, oe: u32) -> bool {
        self.adjacency[atom].iter().any(|&(other, bond)| {
            let b = c.bonds[bond];
            let n = c.atoms[other];
            ((b.definitive && !n.has_octet())
                || (!b.definitive && n.flags & DEFINITIVE != 0 && self.oe[other] < 5 - order))
                && (oe == 0 || self.oe[other] == oe)
        })
    }

    fn allowed_bonds(
        &self,
        c: &mut Candidate,
        atom: usize,
        bond: usize,
        options: &ResonanceOptions,
    ) -> u8 {
        if self.adjacency[atom]
            .iter()
            .all(|&(_, b)| b == bond || c.bonds[b].definitive)
        {
            c.atoms[atom].flags |= LAST_BOND;
        }
        (0..3).fold(0, |bits, i| {
            bits | (self.can_add(c, atom, i + 1, options) << (i * 2))
        })
    }

    fn set_order(&self, c: &mut Candidate, bond: usize, order: u8) {
        for atom in self.ends[bond] {
            c.atoms[atom].tv += order - 1;
        }
        c.bonds[bond] = BondE {
            order,
            definitive: true,
        };
        c.current -= u32::from(order) * 2;
    }

    fn finalize(&self, c: &mut Candidate, atom: usize) {
        if self.oe[atom] < 5 {
            let needed = c.atoms[atom].needed();
            if needed != 0 && c.allowed_left != 0 {
                let mut charge = (needed / 2) as i32;
                if c.allowed_left < 0 {
                    charge = -charge;
                }
                c.allowed_left -= charge;
            }
        }
    }

    fn push(c: &mut Candidate, atom: usize) {
        if c.atoms[atom].flags & STACKED == 0 {
            c.atoms[atom].flags |= STACKED;
            c.stack.push(atom);
        }
    }

    fn pop(c: &mut Candidate) -> Option<usize> {
        while let Some(atom) = c.stack.pop() {
            c.atoms[atom].flags &= !STACKED;
            if c.atoms[atom].flags & DEFINITIVE == 0 {
                return Some(atom);
            }
        }
        None
    }

    fn acceptable(&self, c: &mut Candidate, options: &ResonanceOptions) -> bool {
        self.charges_acceptable(c, options) && self.bonds_acceptable(c)
    }

    /// Whether the formal charges are allowed; records which charges occur.
    fn charges_acceptable(&self, c: &mut Candidate, options: &ResonanceOptions) -> bool {
        let mut incomplete_right_of_c = false;
        let mut nitrogen = false;
        let mut positive_left = false;
        let mut negative_left = false;
        for (i, a) in c.atoms.iter().enumerate() {
            if !(-2..=1).contains(&a.fc) {
                return false;
            }
            if a.fc > 0 {
                c.flags |= HAVE_CATION;
            } else if a.fc < 0 {
                c.flags |= HAVE_ANION;
            }
            let oe = self.oe[i];
            if oe > 4 {
                nitrogen |= oe == 5;
                incomplete_right_of_c |= !a.has_octet();
                if a.fc > 0 && oe > 5 {
                    c.flags |= HAVE_CATION_RIGHT_OF_N;
                }
            } else if a.fc < 0 {
                negative_left = true;
            } else if a.fc > 0 {
                positive_left = true;
            }
            if incomplete_right_of_c && negative_left {
                return false;
            }
        }
        if positive_left
            && !options.unconstrained_cations
            && !(self.total_charge > 0 && c.flags & HAVE_ANION == 0 && !nitrogen)
        {
            return false;
        }
        if negative_left
            && !options.unconstrained_anions
            && !(self.total_charge < 0 && c.flags & HAVE_CATION == 0)
        {
            return false;
        }
        if !options.allow_incomplete_octets && incomplete_right_of_c && c.flags & HAVE_ANION != 0 {
            return false;
        }
        true
    }

    fn bonds_acceptable(&self, c: &mut Candidate) -> bool {
        for (bond, ends) in self.ends.iter().enumerate() {
            let order = c.bonds[bond].order;
            for &atom in ends {
                // No cumulated bonds in aromatic rings.
                if order > 1 && self.aromatic[atom] {
                    if c.atoms[atom].flags & HAS_MULTIPLE != 0 {
                        return false;
                    }
                    c.atoms[atom].flags |= HAS_MULTIPLE;
                }
                if self.oe[atom] < 5 && order > 1 && c.atoms[atom].fc >= 1 {
                    return false;
                }
            }
            let [x, y] = *ends;
            if self.oe[x] < 5 && c.atoms[x].fc != 0 && self.oe[y] < 5 && c.atoms[y].fc != 0 {
                return false;
            }
        }
        true
    }

    fn drawing(&self, c: &Candidate) -> Drawing {
        let mut metrics = Metrics {
            abs_charges: 0,
            same_sign_distance: 0,
            opposite_sign_distance: 0,
            missing: 0,
            weighted_charges: 0,
        };
        let mut sum_charge_indices = 0;
        let charged: Vec<usize> = (0..c.atoms.len()).filter(|&i| c.atoms[i].fc != 0).collect();
        for (i, a) in c.atoms.iter().enumerate() {
            metrics.abs_charges += u32::from(a.fc.unsigned_abs());
            let en = ELECTRONEGATIVITY
                .get(usize::from(self.z[i]))
                .copied()
                .unwrap_or(1000);
            metrics.weighted_charges += i64::from(a.fc) * i64::from(en);
            metrics.missing = metrics.missing.wrapping_add(a.needed());
        }
        for (k, &i) in charged.iter().enumerate() {
            sum_charge_indices += self.atoms[i];
            for &j in &charged[k + 1..] {
                let d = self.distance[i][j];
                if (c.atoms[i].fc > 0) == (c.atoms[j].fc > 0) {
                    metrics.same_sign_distance += d;
                } else {
                    metrics.opposite_sign_distance += d;
                }
            }
        }
        Drawing {
            charges: c.atoms.iter().map(|a| a.fc).collect(),
            orders: c.bonds.iter().map(|b| b.order).collect(),
            metrics,
            sum_charge_indices,
            sum_multiple_bond_indices: (0..c.bonds.len())
                .filter(|&b| c.bonds[b].order > 1)
                .map(|b| self.bond_rank[b])
                .sum(),
            flags: c.flags,
        }
    }

    fn fingerprint(c: &Candidate, atoms: bool, bonds: bool) -> Fingerprint {
        let mut out = Vec::with_capacity(c.atoms.len() * 2 + c.bonds.len());
        if atoms {
            for a in &c.atoms {
                out.extend([a.tv, a.nb]);
            }
        }
        if bonds {
            out.extend(c.bonds.iter().map(|b| b.order));
        }
        out
    }

    /// `checkMetrics`: `(keep, statistics changed)`.
    fn check_metrics(
        drawing: &Drawing,
        stats: &mut Stats,
        options: &ResonanceOptions,
    ) -> (bool, bool) {
        let missing = drawing.metrics.missing;
        let mut changed = false;
        if !stats.seen || missing < stats.min_missing {
            changed = stats.seen;
            stats.seen = true;
            stats.min_missing = missing;
        }
        let right_of_n = drawing.flags & HAVE_CATION_RIGHT_OF_N != 0;
        let separated = drawing.flags & HAVE_CATION != 0 && drawing.flags & HAVE_ANION != 0;
        if options.allow_incomplete_octets || missing <= stats.min_missing {
            if !right_of_n && !stats.no_cation_right_of_n {
                stats.no_cation_right_of_n = true;
                changed = true;
            }
            if !separated && !stats.no_charge_separation {
                stats.no_charge_separation = true;
                changed = true;
            }
        }
        let keep = !((!options.allow_incomplete_octets && missing > stats.min_missing)
            || (!options.unconstrained_cations && right_of_n && stats.no_cation_right_of_n)
            || (!options.allow_charge_separation && separated && stats.no_charge_separation));
        (keep, changed)
    }

    /// `assignFormalChargesAndStore`.
    fn store(&self, mut c: Candidate, store: &mut Store, options: &ResonanceOptions) {
        for (i, a) in c.atoms.iter_mut().enumerate() {
            a.fc = (self.oe[i] as i32 - (i32::from(a.nb) + i32::from(a.tv))) as i8;
        }
        if !self.acceptable(&mut c, options) {
            return;
        }
        let drawing = self.drawing(&c);
        let (keep, changed) = Self::check_metrics(&drawing, &mut store.stats, options);
        let key = Self::fingerprint(&c, true, options.kekule_all);
        let inserted = keep && store.keys.insert(key.clone());
        if inserted {
            *store.degeneracy.entry(drawing.metrics).or_default() += 1;
            store.drawings.push((key, drawing));
        }
        if changed {
            loop {
                let mut removed = false;
                let Store {
                    drawings,
                    keys,
                    degeneracy,
                    stats,
                } = store;
                drawings.retain(|(key, d)| {
                    let (keep, changed) = Self::check_metrics(d, stats, options);
                    removed |= !keep || changed;
                    if !keep {
                        keys.remove(key);
                        if let Some(n) = degeneracy.get_mut(&d.metrics) {
                            *n -= 1;
                            if *n == 0 {
                                degeneracy.remove(&d.metrics);
                            }
                        }
                    }
                    keep
                });
                if !removed {
                    break;
                }
            }
        }
    }

    /// `enumerateNonBonded`.
    fn distribute(
        &self,
        c: &Candidate,
        store: &mut Store,
        options: &ResonanceOptions,
        steps: &mut usize,
    ) -> Result<(), ResonanceError> {
        let mut total = 0u32;
        let mut wanting = Vec::new();
        for (i, a) in c.atoms.iter().enumerate() {
            let needed = a.needed();
            if needed != 0 {
                total = total.wrapping_add(needed);
                wanting.push(i);
            }
        }
        if total < c.current {
            return Ok(());
        }
        if total == c.current {
            let mut next = c.clone();
            for a in &mut next.atoms {
                let nb = a.needed().min(next.current);
                next.current -= nb;
                a.nb = nb as u8;
            }
            self.store(next, store, options);
            return Ok(());
        }
        let short = ((total - c.current - 1) / 2 + 1) as usize;
        if short > wanting.len() {
            return Ok(());
        }
        if wanting.len() > 63 {
            return Err(ResonanceError::SystemTooLarge {
                atoms: c.atoms.len(),
            });
        }
        let mut chosen: u64 = (1 << short) - 1;
        while chosen < (1 << wanting.len()) {
            if *steps >= options.max_steps {
                break;
            }
            *steps += 1;
            let mut next = c.clone();
            let mut possible = true;
            for (k, &i) in wanting.iter().enumerate() {
                let mut electrons = next.atoms[i].needed();
                if chosen >> k & 1 == 1 {
                    electrons = electrons.wrapping_sub(2);
                }
                if electrons > next.current {
                    possible = false;
                    break;
                }
                next.current -= electrons;
                next.atoms[i].nb = electrons as u8;
            }
            if possible {
                self.store(next, store, options);
            }
            // Next word with the same number of bits set.
            let t = (chosen | (chosen - 1)) + 1;
            chosen = t | ((((t & t.wrapping_neg()) / (chosen & chosen.wrapping_neg())) >> 1) - 1);
        }
        Ok(())
    }

    /// `buildCEMap`: every drawing of this system, best first, and the sizes
    /// of the groups with equal metrics.
    fn enumerate(
        &self,
        input: Candidate,
        seed: Candidate,
        options: &ResonanceOptions,
        steps: &mut usize,
    ) -> Result<(Vec<Drawing>, Vec<usize>), ResonanceError> {
        let mut store = Store::default();
        // The input arrangement is kept as given.
        let mut first = input;
        self.acceptable(&mut first, options);
        let drawing = self.drawing(&first);
        let key = Self::fingerprint(&first, true, options.kekule_all);
        *store.degeneracy.entry(drawing.metrics).or_default() += 1;
        store.keys.insert(key.clone());
        store.drawings.push((key, drawing));

        let mut arrangements = HashSet::new();
        let mut pending = vec![seed];
        'search: while let Some(mut c) = pending.pop() {
            if c.stack.is_empty() {
                Self::push(&mut c, 0);
            }
            while let Some(begin) = Self::pop(&mut c) {
                if *steps >= options.max_steps {
                    break 'search;
                }
                *steps += 1;
                let mut chosen = None;
                for &(other, bond) in &self.adjacency[begin] {
                    if c.atoms[other].flags & DEFINITIVE != 0 || c.bonds[bond].definitive {
                        continue;
                    }
                    if chosen.is_none() {
                        chosen = Some((other, bond));
                    } else {
                        Self::push(&mut c, other);
                    }
                }
                let Some((end, bond)) = chosen else { continue };
                let pair = [begin, end];
                let mut allowed = [0u8; 2];
                for (i, &atom) in pair.iter().enumerate() {
                    allowed[i] = self.allowed_bonds(&mut c, atom, bond, options);
                    if c.atoms[atom].flags & LAST_BOND != 0 {
                        c.atoms[atom].flags |= DEFINITIVE;
                    } else {
                        Self::push(&mut c, atom);
                    }
                }
                let allowed = allowed[0] & allowed[1];
                let unmodified = c.clone();
                let mut taken = false;
                for order in 1..=3u8 {
                    let shift = (order - 1) * 2;
                    let left_of_n = self.oe[begin] < 5 || self.oe[end] < 5;
                    if c.current < u32::from(order) * 2
                        || allowed & (1 << shift) == 0
                        || (allowed & (2 << shift) != 0 && left_of_n)
                    {
                        continue;
                    }
                    let apply = |target: &mut Candidate| {
                        self.set_order(target, bond, order);
                        for atom in pair {
                            if target.atoms[atom].flags & LAST_BOND != 0 {
                                self.finalize(target, atom);
                            }
                        }
                    };
                    if taken {
                        let mut fork = unmodified.clone();
                        apply(&mut fork);
                        pending.push(fork);
                    } else {
                        apply(&mut c);
                        taken = true;
                    }
                }
                if !taken {
                    continue 'search;
                }
            }
            if !arrangements.insert(Self::fingerprint(
                &c,
                !options.kekule_all,
                options.kekule_all,
            )) {
                continue;
            }
            self.distribute(&c, &mut store, options, steps)?;
            if store.degeneracy.len() >= options.max_structures {
                break;
            }
        }

        Ok(ranked(store.drawings.into_iter().map(|(_, d)| d).collect()))
    }
}

/// `drawings` best first, and the sizes of the groups with equal metrics.
fn ranked(mut drawings: Vec<Drawing>) -> (Vec<Drawing>, Vec<usize>) {
    drawings.sort_by(|a, b| {
        let (x, y) = (&a.metrics, &b.metrics);
        x.missing
            .cmp(&y.missing)
            .then(x.abs_charges.cmp(&y.abs_charges))
            .then(x.weighted_charges.cmp(&y.weighted_charges))
            .then(y.same_sign_distance.cmp(&x.same_sign_distance))
            .then(y.opposite_sign_distance.cmp(&x.opposite_sign_distance))
            .then(a.sum_charge_indices.cmp(&b.sum_charge_indices))
            .then(
                a.sum_multiple_bond_indices
                    .cmp(&b.sum_multiple_bond_indices),
            )
    });
    let mut groups: Vec<usize> = Vec::new();
    for (i, d) in drawings.iter().enumerate() {
        if i > 0 && d.metrics == drawings[i - 1].metrics {
            *groups
                .last_mut()
                .expect("a group exists after the first drawing") += 1;
        } else {
            groups.push(1);
        }
    }
    (drawings, groups)
}

/// `(summed depth, largest depth, depths, widths)` of a combination.
type CombinationKey = (usize, usize, Vec<usize>, Vec<usize>);

/// The structures of a molecule. Only the per-system drawings are stored;
/// [`Resonance::get`] assembles one structure.
pub struct Resonance {
    base: Molecule,
    systems: Vec<(Vec<usize>, Vec<BondIdx>, Vec<Drawing>)>,
    /// Combination number of each structure, most important first.
    order: Vec<usize>,
    groups: Vec<Vec<usize>>,
    status: ResonanceStatus,
    atom_system: Vec<Option<usize>>,
}

impl Resonance {
    pub fn len(&self) -> usize {
        self.order.len()
    }

    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    pub fn status(&self) -> ResonanceStatus {
        self.status
    }

    /// Number of independent conjugated systems.
    pub fn conjugated_system_count(&self) -> usize {
        self.systems.len()
    }

    /// The conjugated system an atom belongs to.
    pub fn atom_system(&self, atom: AtomIdx) -> Option<usize> {
        self.atom_system.get(atom.0 as usize).copied().flatten()
    }

    /// Whether structure `index` moves a bond whose stereochemistry the input
    /// states, so that the stereo description no longer applies to it.
    pub fn changes_stereo_bond(&self, index: usize) -> bool {
        let Some(molecule) = self.get(index) else {
            return false;
        };
        self.base.bonds().any(|(idx, bond)| {
            let directed = |b: BondOrder| matches!(b, BondOrder::Up | BondOrder::Down);
            let new = molecule.bond(idx).order;
            if directed(bond.order) {
                return new != bond.order;
            }
            bond.order == BondOrder::Double
                && new != BondOrder::Double
                && [bond.atom1, bond.atom2].iter().any(|&a| {
                    self.base
                        .neighbors(a)
                        .any(|(_, b)| directed(self.base.bond(b).order))
                })
        })
    }

    /// Structure `index`, most important first. Atom and bond indices are
    /// those of the input; bonds are Kekulé and hydrogen counts explicit.
    pub fn get(&self, index: usize) -> Option<Molecule> {
        let mut combination = *self.order.get(index)?;
        let mut choice = vec![0usize; self.systems.len()];
        for g in (0..self.systems.len()).rev() {
            let stride: usize = self.groups[..g]
                .iter()
                .map(|s| s.iter().sum::<usize>())
                .product();
            choice[g] = combination / stride;
            combination %= stride;
        }
        let mut molecule = self.base.clone();
        for (g, (atoms, bonds, drawings)) in self.systems.iter().enumerate() {
            let drawing = &drawings[choice[g]];
            for (&atom, &charge) in atoms.iter().zip(&drawing.charges) {
                molecule.set_charge(AtomIdx(atom as u32), charge);
            }
            for (&bond, &order) in bonds.iter().zip(&drawing.orders) {
                let old = molecule.bond(bond).order;
                let new = match order {
                    // Keep a `/` or `\` mark on a bond that stays single.
                    1 if matches!(old, BondOrder::Up | BondOrder::Down) => old,
                    1 => BondOrder::Single,
                    2 => BondOrder::Double,
                    _ => BondOrder::Triple,
                };
                if new != old {
                    molecule.set_bond_order(bond, new);
                }
            }
        }
        Some(molecule)
    }

    pub fn iter(&self) -> impl Iterator<Item = Molecule> + '_ {
        (0..self.len()).filter_map(|i| self.get(i))
    }
}

/// RDKit's aromaticity view of `mol` with Kekulé bond orders, explicit
/// hydrogen counts, and its conjugated bonds and aromatic atoms.
fn prepare(mol: &Molecule) -> Result<(Molecule, Vec<bool>, Vec<bool>), ResonanceError> {
    let view = crate::descriptors::descriptor_aromaticity(mol);
    let view: &Molecule = &view;
    let conjugated: Vec<bool> = view
        .bonds()
        .map(|(b, _)| chematic_smarts::rdkit_bond_is_conjugated(view, b))
        .collect();
    let aromatic: Vec<bool> = view.atoms().map(|(_, a)| a.aromatic).collect();
    let mut kekule = chematic_core::kekulize(view).map_err(|_| ResonanceError::NotKekulizable)?;
    if let Some(canonical) = chematic_perception::rdkit_canon::rdkit_canonical_kekule(view, &kekule)
    {
        kekule = canonical;
    }
    let hydrogens: Vec<u8> = view
        .atoms()
        .map(|(a, _)| implicit_hcount(view, a))
        .collect();
    let mut base = view.clone();
    for (bond, order) in kekule {
        base.set_bond_order(bond, order);
    }
    for (i, h) in hydrogens.into_iter().enumerate() {
        base.set_hydrogen_count(AtomIdx(i as u32), Some(h));
        base.set_atom_aromatic(AtomIdx(i as u32), false);
    }
    Ok((base, conjugated, aromatic))
}

fn bond_valence(order: BondOrder) -> u8 {
    match order {
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
        _ => 0,
    }
}

fn check_input(mol: &Molecule, options: &ResonanceOptions) -> Result<(), ResonanceError> {
    for (field, value) in [
        ("max_structures", options.max_structures),
        ("max_steps", options.max_steps),
    ] {
        if value == 0 || (field == "max_structures" && value > 1_000_000) {
            return Err(ResonanceError::InvalidLimit { field, value });
        }
    }
    if mol.atom_count() == 0 {
        return Err(ResonanceError::EmptyMolecule);
    }
    if let Some((atom, _)) = mol.atoms().find(|(_, a)| a.wildcard) {
        return Err(ResonanceError::QueryAtom { atom });
    }
    if let Some((bond, _)) = mol.bonds().find(|(_, b)| {
        matches!(
            b.order,
            BondOrder::QueryAny
                | BondOrder::QuerySingleOrDouble
                | BondOrder::QuerySingleOrAromatic
                | BondOrder::QueryDoubleOrAromatic
        )
    }) {
        return Err(ResonanceError::QueryBond { bond });
    }
    Ok(())
}

/// Conjugated system of each bond (`usize::MAX` for none) and their number,
/// numbered by their first bond.
fn number_systems(
    base: &Molecule,
    rank: &[BondIdx],
    adjacency: &[Vec<(usize, usize)>],
    is_conjugated: impl Fn(usize) -> bool,
) -> (Vec<usize>, usize) {
    let mut bond_system = vec![usize::MAX; rank.len()];
    let mut system_count = 0;
    for seed in 0..rank.len() {
        if !is_conjugated(seed) || bond_system[seed] != usize::MAX {
            continue;
        }
        let mut stack = vec![seed];
        bond_system[seed] = system_count;
        while let Some(r) = stack.pop() {
            let bond = base.bond(rank[r]);
            for atom in [bond.atom1, bond.atom2] {
                for &(_, next) in &adjacency[atom.0 as usize] {
                    if is_conjugated(next) && bond_system[next] == usize::MAX {
                        bond_system[next] = system_count;
                        stack.push(next);
                    }
                }
            }
        }
        system_count += 1;
    }
    (bond_system, system_count)
}

/// Cap the number of complete structures at `max`, dropping the worst groups
/// of each system. Returns the number and whether anything was dropped.
fn cap_structures<T>(
    groups: &mut [Vec<usize>],
    systems: &mut [(T, Vec<BondIdx>, Vec<Drawing>)],
    max: usize,
) -> (usize, bool) {
    let mut length = 1usize;
    let mut capped = false;
    for sizes in groups.iter() {
        let product = length.saturating_mul(sizes.iter().sum());
        capped |= product > max;
        length = product.min(max);
    }
    // Over the cap, keep only the best groups of each system, widening the
    // systems in turn until the cap is filled.
    if length == max {
        let mut depth = vec![0usize; groups.len()];
        let mut width = vec![0usize; groups.len()];
        let mut size = 0usize;
        while size < length {
            size = 1;
            let mut widened = false;
            for g in 0..groups.len() {
                if size >= length {
                    break;
                }
                if depth[g] < groups[g].len() {
                    width[g] += groups[g][depth[g]];
                    depth[g] += 1;
                    widened = true;
                }
                size = size.saturating_mul(width[g]);
            }
            if !widened {
                break;
            }
        }
        for g in 0..groups.len() {
            capped |= depth[g] < groups[g].len();
            groups[g].truncate(depth[g]);
            systems[g].2.truncate(groups[g].iter().sum());
        }
    }
    (length, capped)
}

/// Combinations in order of (summed depth, largest depth, depths, widths).
fn combination_order(groups: &[Vec<usize>], length: usize) -> Vec<usize> {
    let mut keyed: Vec<(CombinationKey, usize)> = (0..length)
        .map(|index| {
            let mut rest = index;
            let mut depths = vec![0usize; groups.len()];
            let mut widths = vec![0usize; groups.len()];
            for g in (0..groups.len()).rev() {
                let stride: usize = groups[..g]
                    .iter()
                    .map(|s| s.iter().sum::<usize>())
                    .product();
                let mut within = rest / stride;
                rest %= stride;
                while within >= groups[g][depths[g]] {
                    within -= groups[g][depths[g]];
                    depths[g] += 1;
                }
                widths[g] = within;
            }
            let sum = depths.iter().sum();
            let largest = depths.iter().copied().max().unwrap_or(0);
            ((sum, largest, depths, widths), index)
        })
        .collect();
    keyed.sort();
    keyed.into_iter().map(|(_, i)| i).collect()
}

impl System {
    #[allow(clippy::too_many_arguments)]
    fn new(
        base: &Molecule,
        rank: &[BondIdx],
        adjacency: &[Vec<(usize, usize)>],
        bond_system: &[usize],
        aromatic: &[bool],
        s: usize,
        atom_system: &[Option<usize>],
        total_charge: i32,
    ) -> Self {
        let n = base.atom_count();
        let atoms: Vec<usize> = (0..n).filter(|&a| atom_system[a] == Some(s)).collect();
        let local: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
        let ranks: Vec<usize> = (0..rank.len()).filter(|&r| bond_system[r] == s).collect();
        let local_bond: HashMap<usize, usize> =
            ranks.iter().enumerate().map(|(i, &r)| (r, i)).collect();
        let ends: Vec<[usize; 2]> = ranks
            .iter()
            .map(|&r| {
                let b = base.bond(rank[r]);
                [local[&(b.atom1.0 as usize)], local[&(b.atom2.0 as usize)]]
            })
            .collect();
        let system_adjacency: Vec<Vec<(usize, usize)>> = atoms
            .iter()
            .map(|&a| {
                adjacency[a]
                    .iter()
                    .filter(|(_, r)| bond_system[*r] == s)
                    .map(|&(o, r)| (local[&o], local_bond[&r]))
                    .collect()
            })
            .collect();
        let distance = atoms
            .iter()
            .map(|&from| {
                let mut d = vec![100_000_000u32; n];
                d[from] = 0;
                let mut queue = VecDeque::from([from]);
                while let Some(a) = queue.pop_front() {
                    for &(o, _) in &adjacency[a] {
                        if d[o] > d[a] + 1 {
                            d[o] = d[a] + 1;
                            queue.push_back(o);
                        }
                    }
                }
                atoms.iter().map(|&a| d[a]).collect()
            })
            .collect();
        let z: Vec<u8> = atoms
            .iter()
            .map(|&a| base.atom(AtomIdx(a as u32)).element.atomic_number())
            .collect();
        let oe: Vec<u32> = z.iter().map(|&z| outer_electrons(z)).collect();
        System {
            bonds: ranks.iter().map(|&r| rank[r]).collect(),
            bond_rank: ranks,
            ends,
            adjacency: system_adjacency,
            oe,
            z,
            aromatic: atoms.iter().map(|&a| aromatic[a]).collect(),
            distance,
            total_charge,
            atoms,
        }
    }

    /// The input arrangement and the empty one to build from.
    fn start(&self, base: &Molecule) -> (Candidate, Candidate) {
        let mut input = Candidate {
            atoms: Vec::with_capacity(self.atoms.len()),
            bonds: Vec::with_capacity(self.bonds.len()),
            current: 0,
            allowed_left: self.total_charge,
            flags: 0,
            stack: Vec::new(),
        };
        let mut seed = input.clone();
        let mut electrons = 0i32;
        for &b in &self.bonds {
            let order = bond_valence(base.bond(b).order);
            electrons += 2 * i32::from(order);
            input.bonds.push(BondE {
                order,
                definitive: false,
            });
            seed.bonds.push(BondE {
                order: 1,
                definitive: false,
            });
        }
        for (i, &a) in self.atoms.iter().enumerate() {
            let idx = AtomIdx(a as u32);
            let atom = base.atom(idx);
            let h = implicit_hcount(base, idx);
            let valence: i32 = i32::from(h)
                + base
                    .neighbors(idx)
                    .map(|(_, b)| i32::from(bond_valence(base.bond(b).order)))
                    .sum::<i32>();
            let free = self.oe[i] as i32 - valence - i32::from(atom.charge);
            electrons += free;
            let dative = base
                .neighbors(idx)
                .filter(|(_, b)| bond_valence(base.bond(*b).order) == 0)
                .count();
            let degree = (base.degree(idx) + usize::from(h)).saturating_sub(dative);
            input.atoms.push(AtomE {
                nb: free as u8,
                tv: valence as u8,
                fc: atom.charge,
                flags: 0,
            });
            seed.atoms.push(AtomE {
                nb: 0,
                tv: degree as u8,
                fc: 0,
                flags: 0,
            });
        }
        seed.current = electrons.max(0) as u32;
        (input, seed)
    }
}

/// Enumerate the resonance structures of `mol`, following RDKit's
/// `ResonanceMolSupplier` for which drawings count and how they are ordered.
///
/// Hydrogens never move (this is not tautomer enumeration). Tetrahedral
/// stereo marks are kept; see [`Resonance::changes_stereo_bond`] for double
/// bond stereo.
pub fn enumerate_resonance(
    mol: &Molecule,
    options: &ResonanceOptions,
) -> Result<Resonance, ResonanceError> {
    check_input(mol, options)?;
    let mut options = *options;
    if options.unconstrained_cations {
        options.allow_charge_separation = true;
        options.allow_incomplete_octets = true;
    }
    options.allow_charge_separation |= options.unconstrained_anions;

    let (base, conjugated, aromatic) = prepare(mol)?;
    let n = base.atom_count();
    let rank = base.rdkit_bond_order();
    let mut adjacency: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (r, &b) in rank.iter().enumerate() {
        let bond = base.bond(b);
        let (x, y) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adjacency[x].push((y, r));
        adjacency[y].push((x, r));
    }
    let is_conjugated = |r: usize| conjugated[rank[r].0 as usize];

    let (bond_system, system_count) = number_systems(&base, &rank, &adjacency, is_conjugated);

    let mut atom_system: Vec<Option<usize>> = vec![None; n];
    for (r, &s) in bond_system.iter().enumerate() {
        if s != usize::MAX {
            let bond = base.bond(rank[r]);
            atom_system[bond.atom1.0 as usize] = Some(s);
            atom_system[bond.atom2.0 as usize] = Some(s);
        }
    }
    // RDKit sums the charge over the atoms of every conjugated system.
    let total_charge: i32 = base
        .atoms()
        .filter(|(a, _)| atom_system[a.0 as usize].is_some())
        .map(|(_, a)| i32::from(a.charge))
        .sum();

    let mut systems = Vec::with_capacity(system_count);
    let mut groups = Vec::with_capacity(system_count);
    let mut steps = 0;
    for s in 0..system_count {
        let system = System::new(
            &base,
            &rank,
            &adjacency,
            &bond_system,
            &aromatic,
            s,
            atom_system.as_slice(),
            total_charge,
        );
        let (input, seed) = system.start(&base);
        // The single bonds every drawing has are counted when a bond is placed.
        let (drawings, sizes) = system.enumerate(input, seed, &options, &mut steps)?;
        groups.push(sizes);
        systems.push((system.atoms, system.bonds, drawings));
    }

    let (length, capped) = cap_structures(&mut groups, &mut systems, options.max_structures);

    let order = combination_order(&groups, length);

    let status = if steps >= options.max_steps {
        ResonanceStatus::StepLimit
    } else if capped {
        ResonanceStatus::StructureLimit
    } else {
        ResonanceStatus::Complete
    };
    Ok(Resonance {
        base,
        systems,
        order,
        groups,
        status,
        atom_system,
    })
}
