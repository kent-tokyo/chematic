//! Bond-order, charge and mobile-hydrogen restoration for one InChI
//! component.
//!
//! An InChI main layer gives the heavy-atom skeleton, fixed hydrogen counts,
//! mobile-hydrogen groups (`(H2,3,4)`, `(H-,5,6)`) and the component's total
//! charge, but no bond orders and no charge positions. This module searches
//! for an assignment of
//! - extra bond order (double/triple) on skeleton bonds,
//! - each mobile hydrogen (and mobile negative charge) to one group atom,
//! - the remaining charge to atoms,
//!
//! such that every main-group atom ends on one of its allowed valences.
//! Atoms are filled most-constrained-first with backtracking under a step
//! budget, preferring a bond to another unsatisfied atom, then a mobile
//! hydrogen, then a bond to a hypervalent-capable neighbour, then a charge.

/// One mobile-hydrogen group of the hydrogen layer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MobileGroup {
    /// Hydrogens shared by the group.
    pub hydrogens: u32,
    /// Negative charges shared by the group (`(H-,..)`).
    pub negative: u32,
    /// Component-local atom indices (0-based).
    pub atoms: Vec<usize>,
}

/// The heavy-atom skeleton of one component.
#[derive(Debug, Clone, Default)]
pub(crate) struct Skeleton {
    /// Atomic numbers, in InChI order.
    pub atomic_numbers: Vec<u8>,
    /// Fixed hydrogen counts.
    pub hydrogens: Vec<u32>,
    /// Bonds between component-local atom indices.
    pub bonds: Vec<(usize, usize)>,
    pub mobile: Vec<MobileGroup>,
    /// Total formal charge.
    pub charge: i32,
    /// Bonds the double-bond stereo layer names, so they are double.
    pub stereo_doubles: Vec<usize>,
    /// Atoms that carry a positive charge because a proton was added to an
    /// anion of the `/q` layer (the ammonium end of a zwitterion).
    pub fixed_onium: Vec<usize>,
}

/// A restored component.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Restored {
    /// Bond orders (1..=3), parallel to [`Skeleton::bonds`].
    pub orders: Vec<u8>,
    /// Formal charges per atom.
    pub charges: Vec<i32>,
    /// Total hydrogens per atom (fixed + mobile).
    pub hydrogens: Vec<u32>,
}

/// Search steps allowed per component before giving up.
const STEP_BUDGET: usize = 200_000;
/// Search steps times atoms allowed per pass: each step scans every atom, so
/// this bounds the time on very large components. Components of up to 250
/// atoms get the full [`STEP_BUDGET`].
const WORK_BUDGET: usize = 50_000_000;
/// Largest component for which radicals are first placed on carbon only.
const CARBON_FIRST_ATOMS: usize = 250;
/// Untried moves the search may hold across all levels, bounding its memory.
const MAX_PENDING_MOVES: usize = 4_000_000;
/// Steps for the zwitterion passes, which also run on structures that no
/// assignment fits: a real zwitterion needs about one step per double bond.
const ONIUM_STEP_BUDGET: usize = 2_000;

/// Valence electrons of a main-group element, and whether it is in period 2
/// (no expanded octet). `None` for elements left unconstrained (metals,
/// hydrogen, unknowns).
fn main_group(z: u8) -> Option<(i32, bool)> {
    let e = match z {
        5 | 13 | 31 | 49 | 81 => 3,
        6 | 14 | 32 | 50 | 82 => 4,
        7 | 15 | 33 | 51 | 83 => 5,
        8 | 16 | 34 | 52 | 84 => 6,
        9 | 17 | 35 | 53 | 85 => 7,
        2 | 10 | 18 | 36 | 54 | 86 => 8,
        _ => return None,
    };
    Some((e, (5..=9).contains(&z)))
}

/// Allowed total valences (bond orders + hydrogens) for an element at a
/// charge. `None` means unconstrained.
fn allowed(z: u8, charge: i32) -> Option<&'static [u32]> {
    let (e, period2) = main_group(z)?;
    let e = e - charge;
    Some(match (e, period2) {
        (5, true) if charge == 0 && z == 7 => &[3, 5],
        (1, _) => &[1],
        (2, _) => &[2],
        (3, _) => &[3],
        (4, _) => &[4],
        (5, true) => &[3],
        (6, true) => &[2],
        (7, true) => &[1],
        (5, false) => &[3, 5],
        (6, false) => &[2, 4, 6],
        (7, false) => &[1, 3, 5, 7],
        // Noble gases in compounds (XeF2), and heavy halogen anions that
        // take more bonds (triiodide, tetrachloroiodate).
        (8, _) if matches!(z, 36 | 54 | 86) && charge == 0 => &[0, 2, 4, 6, 8],
        (8, _) if matches!(z, 35 | 53) => &[0, 2, 4],
        (8, _) | (0, _) => &[0],
        _ => &[],
    })
}

struct Search<'a> {
    sk: &'a Skeleton,
    /// (neighbour, bond index) per atom.
    adj: Vec<Vec<(usize, usize)>>,
    orders: Vec<u8>,
    charges: Vec<i32>,
    mobile_h: Vec<u32>,
    group_h_left: Vec<u32>,
    group_neg_left: Vec<u32>,
    /// Charge not yet placed (beyond the groups' negative charges).
    free_charge: i32,
    valence: Vec<u32>,
    /// Unpaired electrons placed (last-resort pass only).
    radicals: Vec<u32>,
    /// Valence above atoms' lowest allowed valence the pass may use.
    excess_budget: u32,
    /// Valence above lowest allowed valence in the current state.
    excess_now: u32,
    allow_radicals: bool,
    radicals_on_carbon_only: bool,
    steps: usize,
    /// Whether this is a zwitterion pass.
    onium: bool,
    /// Ring membership per atom and per bond.
    in_ring: Vec<bool>,
    ring_bond: Vec<bool>,
}

impl Search<'_> {
    fn set(&self, a: usize) -> Option<&'static [u32]> {
        allowed(self.sk.atomic_numbers[a], self.charges[a])
    }

    /// Halogens take multiple bonds only to oxygen (perchlorate, iodate).
    fn may_double(&self, a: usize, b: usize) -> bool {
        let halogen = |z: u8| matches!(z, 9 | 17 | 35 | 53 | 85);
        let (za, zb) = (self.sk.atomic_numbers[a], self.sk.atomic_numbers[b]);
        !(halogen(za) && zb != 8 || halogen(zb) && za != 8)
    }

    /// Raising ring bond `bond` (a-b) to double would give a carbon two
    /// double ring bonds: a cyclic allene. Refused before the radical pass;
    /// that pass keeps them, as RDKit's reader does for an aryl InChI cut
    /// from a metal (`C1=CC=C=C[CH]1`).
    fn ring_cumulene(&self, a: usize, b: usize, bond: usize) -> bool {
        !self.allow_radicals
            && self.orders[bond] == 1
            && self.ring_bond[bond]
            && [a, b].into_iter().any(|x| {
                self.sk.atomic_numbers[x] == 6
                    && self.adj[x]
                        .iter()
                        .any(|&(_, o)| o != bond && self.ring_bond[o] && self.orders[o] >= 2)
            })
    }

    /// A terminal oxygen or sulfur.
    fn is_oxo(&self, a: usize) -> bool {
        matches!(self.sk.atomic_numbers[a], 8 | 16) && self.adj[a].len() == 1
    }

    fn excess(&self, a: usize) -> u32 {
        match self.set(a).and_then(|s| s.first()) {
            Some(&base) => self.valence[a].saturating_sub(base),
            None => 0,
        }
    }

    fn satisfied(&self, a: usize) -> bool {
        self.set(a).is_none_or(|s| s.contains(&self.valence[a]))
    }

    /// Whether `a` can take one more unit of valence and stay fixable.
    fn has_room(&self, a: usize) -> bool {
        self.set(a).is_some_and(|s| {
            s.iter().any(|&v| v > self.valence[a])
                && (self.valence[a] < s[0] || self.excess_now < self.excess_budget)
        })
    }

    /// The choices that change atom `a`, in preference order.
    fn moves(&self, a: usize) -> Vec<Move> {
        let mut out = Vec::new();
        if self.has_room(a) {
            let mut bonded: Vec<Move> = Vec::new();
            for &(b, bond) in &self.adj[a] {
                if self.orders[bond] < 3
                    && self.has_room(b)
                    && self.may_double(a, b)
                    && !self.ring_cumulene(a, b, bond)
                {
                    let m = Move::Bond(bond);
                    if self.satisfied(b) {
                        bonded.push(m);
                    } else {
                        out.push(m);
                    }
                }
            }
            // Oxo first: a double bond to a terminal oxygen before other
            // partners or a mobile hydrogen (P(=O)N-, not P(O)=N-, which
            // InChI would not treat as the same mobile-H structure).
            let is_oxo = |b: usize| self.is_oxo(b);
            let partner = |m: &Move| match *m {
                Move::Bond(bond) => {
                    let (x, y) = self.sk.bonds[bond];
                    if x == a { y } else { x }
                }
                _ => a,
            };
            out.sort_by_key(|m| !is_oxo(partner(m)));
            bonded.sort_by_key(|m| !is_oxo(partner(m)));
            if is_oxo(a) {
                out.append(&mut bonded);
            }
            for (g, group) in self.sk.mobile.iter().enumerate() {
                if self.group_h_left[g] > 0 && group.atoms.contains(&a) {
                    out.push(Move::MobileH(g, a));
                }
            }
            out.extend(bonded);
        }
        for (g, group) in self.sk.mobile.iter().enumerate() {
            if self.group_neg_left[g] > 0 && group.atoms.contains(&a) {
                out.push(Move::MobileNeg(g, a));
            }
        }
        // In a group that lost a proton, an oxygen or sulfur takes the charge
        // and leaves the hydrogen to a nitrogen.
        if matches!(self.sk.atomic_numbers[a], 8 | 16) {
            out.sort_by_key(|m| matches!(m, Move::MobileH(..)));
        }
        if self.allow_radicals
            && self.has_room(a)
            && (self.sk.atomic_numbers[a] == 6 || !self.radicals_on_carbon_only)
        {
            out.push(Move::Radical(a));
        }
        out
    }

    fn apply(&mut self, m: Move, sign: i32) {
        let step = |x: &mut u32| {
            *x = (*x as i32 + sign) as u32;
        };
        match m {
            Move::Bond(bond) => {
                let (a, b) = self.sk.bonds[bond];
                self.orders[bond] = (i32::from(self.orders[bond]) + sign) as u8;
                step(&mut self.valence[a]);
                step(&mut self.valence[b]);
            }
            Move::MobileH(g, a) => {
                step(&mut self.mobile_h[a]);
                step(&mut self.valence[a]);
                self.group_h_left[g] = (self.group_h_left[g] as i32 - sign) as u32;
            }
            Move::MobileNeg(g, a) => {
                self.charges[a] -= sign;
                self.group_neg_left[g] = (self.group_neg_left[g] as i32 - sign) as u32;
            }
            Move::Charge(a, c) => {
                self.charges[a] += c * sign;
                self.free_charge -= c * sign;
            }
            Move::Radical(a) => {
                step(&mut self.radicals[a]);
                step(&mut self.valence[a]);
            }
        }
    }

    fn step_limit(&self) -> usize {
        let n = self.sk.atomic_numbers.len().max(1);
        // A restorable component needs about one step per double bond or
        // mobile hydrogen, so up to 5,000 atoms always get two per atom.
        let floor = if n <= 5_000 { 2 * n } else { 0 };
        let budget = if self.onium {
            ONIUM_STEP_BUDGET.max(2 * n)
        } else {
            STEP_BUDGET
        };
        budget.min((WORK_BUDGET / n).max(floor))
    }

    /// Depth-first search over [`Self::expand`], with an explicit stack: the
    /// depth grows with the size of the component.
    fn solve(&mut self) -> bool {
        // Per level: the moves left to try and the one now applied.
        let mut stack: Vec<(std::vec::IntoIter<Move>, Option<Move>)> = Vec::new();
        let limit = self.step_limit();
        let mut pending = 0usize;
        'descend: loop {
            match self.expand() {
                Node::Solved => return true,
                Node::DeadEnd => {}
                Node::Branch(moves) => {
                    pending += moves.len();
                    if pending > MAX_PENDING_MOVES {
                        return false;
                    }
                    stack.push((moves.into_iter(), None));
                }
            }
            while let Some((moves, applied)) = stack.last_mut() {
                if let Some(m) = applied.take() {
                    self.apply(m, -1);
                    if self.steps > limit {
                        pending -= moves.len();
                        stack.pop();
                        continue;
                    }
                }
                if let Some(m) = moves.next() {
                    *applied = Some(m);
                    self.apply(m, 1);
                    continue 'descend;
                }
                stack.pop();
            }
            return false;
        }
    }

    /// Examine the current state.
    fn expand(&mut self) -> Node {
        self.steps += 1;
        if self.steps > self.step_limit() {
            return Node::DeadEnd;
        }
        let n = self.sk.atomic_numbers.len();
        self.excess_now = (0..n).map(|a| self.excess(a)).sum();
        if self.excess_now > self.excess_budget {
            return Node::DeadEnd;
        }
        if self.free_charge != 0 {
            return Node::Branch(self.charge_sites());
        }
        // Most constrained unsatisfied atom.
        let mut best: Option<(usize, Vec<Move>)> = None;
        for a in 0..n {
            if self.satisfied(a) {
                continue;
            }
            let moves = self.moves(a);
            if moves.is_empty() {
                return Node::DeadEnd;
            }
            // Fewest choices first; on a tie, terminal oxygens first so
            // they settle as oxo groups.
            let key = (moves.len(), !self.is_oxo(a));
            if best
                .as_ref()
                .is_none_or(|(b, m)| key < (m.len(), !self.is_oxo(*b)))
            {
                best = Some((a, moves));
            }
        }
        match best {
            Some((_, moves)) => Node::Branch(moves),
            None => match self.pending_resource() {
                None => Node::Solved,
                Some(moves) => Node::Branch(moves),
            },
        }
    }

    /// Every atom is satisfied but hydrogens or charges are left to place:
    /// the ways to place the next one.
    fn pending_resource(&self) -> Option<Vec<Move>> {
        for (g, group) in self.sk.mobile.iter().enumerate() {
            if self.group_h_left[g] > 0 {
                return Some(group.atoms.iter().map(|&a| Move::MobileH(g, a)).collect());
            }
            if self.group_neg_left[g] > 0 {
                // The charge goes to an oxygen or sulfur before a nitrogen.
                let mut atoms = group.atoms.clone();
                atoms.sort_by_key(|&a| !matches!(self.sk.atomic_numbers[a], 8 | 16));
                return Some(atoms.into_iter().map(|a| Move::MobileNeg(g, a)).collect());
            }
        }
        None
    }

    /// Where the next unit of the component's charge can go, most likely
    /// first: metals, atoms over their neutral valence (quaternary N, B with
    /// four bonds), then onium (N, P, S, O) or anion (O, S, N, halogen)
    /// sites, then the rest; fewer hydrogens first within each. A cation
    /// goes first to an onium site already at its neutral valence in heavy
    /// bonds alone, with no hydrogen and outside every mobile group (the
    /// ring N of an N-alkylpyridinium, the ring O of a phenoxazinium; ring
    /// atoms only, so a dialkylamino group stays neutral):
    /// InChI keeps such a charge, so a charge it kept usually sits there.
    fn charge_sites(&self) -> Vec<Move> {
        let sign = self.free_charge.signum();
        let n = self.sk.atomic_numbers.len();
        let rank = |a: usize| -> (u8, bool, u32, usize) {
            let z = self.sk.atomic_numbers[a];
            let h = self.sk.hydrogens[a];
            let Some(set) = self.set(a) else {
                return (0, true, h, a);
            };
            let v = self.valence[a];
            if set.first().is_none_or(|&min| v > min) && !set.contains(&v) {
                return (1, true, h, a);
            }
            let fixed_onium = sign > 0
                && self.in_ring[a]
                && h == 0
                && main_group(z).is_some_and(|(e, _)| self.adj[a].len() as i32 == 8 - e)
                && !self.sk.mobile.iter().any(|g| g.atoms.contains(&a));
            let in_charged_group = self
                .sk
                .mobile
                .iter()
                .any(|g| g.negative > 0 && g.atoms.contains(&a));
            let preferred: &[u8] = if sign > 0 {
                &[7, 15, 16, 8, 34]
            } else {
                &[8, 16, 7, 34, 9, 17, 35, 53]
            };
            // The nitrogen of a sulfonimide anion, not one of its oxygens.
            let sulfonimide = sign < 0
                && z == 7
                && h == 0
                && self.adj[a].len() == 2
                && self.adj[a]
                    .iter()
                    .all(|&(b, _)| self.sk.atomic_numbers[b] == 16 && self.adj[b].len() == 4);
            match preferred.iter().position(|&p| p == z) {
                Some(_) if fixed_onium => (2, false, h, a),
                Some(_) if sulfonimide => (2, false, h, a),
                // An anion goes elsewhere before doubling up on a group that
                // already carries a mobile negative charge (anthranilate
                // N-anion, not a carboxylate dianion).
                Some(i) if sign < 0 && in_charged_group => (40 + i as u8, true, h, a),
                Some(i) => (3 + i as u8, true, h, a),
                None => (u8::MAX, true, h, a),
            }
        };
        // Carbon, nitrogen and oxygen take one unit of charge at most
        // (no `[N+2]`).
        let mut order: Vec<usize> = (0..n)
            .filter(|&a| {
                sign < 0 || self.charges[a] < 1 || !matches!(self.sk.atomic_numbers[a], 6..=8)
            })
            .collect();
        order.sort_by_key(|&a| rank(a));
        order.into_iter().map(|a| Move::Charge(a, sign)).collect()
    }
}

/// What [`Search::expand`] found at the current state.
enum Node {
    Solved,
    DeadEnd,
    /// The moves to try, in order.
    Branch(Vec<Move>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Move {
    Bond(usize),
    MobileH(usize, usize),
    MobileNeg(usize, usize),
    Charge(usize, i32),
    Radical(usize),
}

/// Restore one component, or `None` when no consistent structure is found
/// within the step budget.
///
/// Passes, each tried only when the previous one fails, allow more valence
/// above atoms' lowest valence (sulfones, phosphates, and neutral
/// pentavalent nitrogen in nitro groups, N-oxides and azides, which
/// [`separate_pentavalent_n`] later charge-separates), so thiophene stays
/// divalent at sulfur. The last pass allows unpaired electrons, which InChI
/// leaves where it disconnected a metal.
pub(crate) fn restore(sk: &Skeleton) -> Option<Restored> {
    // No structure carries this much charge; searching would only burn the
    // step budget.
    if sk.charge.unsigned_abs() as u64 > 64 + 8 * sk.atomic_numbers.len() as u64 {
        return None;
    }
    // The bonds named by the stereo layer are double. Should no structure
    // fit that (a layer that does not belong to this skeleton), ignore it.
    let hinted = (!sk.stereo_doubles.is_empty())
        .then(|| restore_with(sk, &sk.stereo_doubles))
        .flatten();
    hinted.or_else(|| restore_with(sk, &[])).map(|mut r| {
        separate_pentavalent_n(sk, &mut r);
        r
    })
}

fn restore_with(sk: &Skeleton, doubles: &[usize]) -> Option<Restored> {
    let pass = |budget, radicals, onium: &[(usize, i32)]| {
        restore_pass(sk, budget, radicals, onium, doubles)
    };
    let closed = [0, 2, 4, 8, u32::MAX]
        .into_iter()
        .find_map(|budget| pass(budget, Radicals::No, &[]));
    closed
        .or_else(|| {
            // A zwitterion: an onium atom whose counter-charge sits elsewhere
            // in the component (betaine), so the total charge does not say so.
            let onium = onium_sites(sk);
            if onium.is_empty() {
                return None;
            }
            [0, u32::MAX]
                .into_iter()
                .find_map(|budget| pass(budget, Radicals::No, &onium))
        })
        .or_else(|| {
            // Carbon is tried first; on very large components, where each
            // failing pass costs its whole step budget, only once.
            let choices: &[Radicals] = if sk.atomic_numbers.len() <= CARBON_FIRST_ATOMS {
                &[Radicals::Carbon, Radicals::Any]
            } else {
                &[Radicals::Any]
            };
            [0, u32::MAX].into_iter().find_map(|budget| {
                choices
                    .iter()
                    .find_map(|&radicals| pass(budget, radicals, &[]))
            })
        })
}

/// Where unpaired electrons may be placed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Radicals {
    No,
    Carbon,
    Any,
}

/// Atoms whose skeleton bonds and fixed hydrogens already exceed the neutral
/// valence by one in a way only a charge explains, with that charge: four on
/// N or P, three on O or S (+1), four on B (-1; its counter-charge is placed
/// by the search, as in BF2 dyes and NHC boranes).
fn onium_sites(sk: &Skeleton) -> Vec<(usize, i32)> {
    let mut valence = sk.hydrogens.clone();
    for &(a, b) in &sk.bonds {
        valence[a] += 1;
        valence[b] += 1;
    }
    (0..sk.atomic_numbers.len())
        .filter(|&a| !sk.mobile.iter().any(|g| g.atoms.contains(&a)))
        .filter_map(|a| match (sk.atomic_numbers[a], valence[a]) {
            (7 | 15, 4) | (8 | 16, 3) => Some((a, 1)),
            (5, 4) => Some((a, -1)),
            _ => None,
        })
        .collect()
}

/// Rewrite neutral pentavalent nitrogen as RDKit's `MolFromInchi` cleanup
/// does: `N(=O)=O` becomes `[N+](=O)[O-]`, `N=N#N` becomes `N=[N+]=[N-]`.
fn separate_pentavalent_n(sk: &Skeleton, r: &mut Restored) {
    let n = sk.atomic_numbers.len();
    for a in 0..n {
        if sk.atomic_numbers[a] != 7 || r.charges[a] != 0 {
            continue;
        }
        let valence: u32 = r.hydrogens[a]
            + sk.bonds
                .iter()
                .zip(&r.orders)
                .filter(|((x, y), _)| *x == a || *y == a)
                .map(|(_, &o)| u32::from(o))
                .sum::<u32>();
        if valence != 5 {
            continue;
        }
        // Prefer a multiply bonded neutral oxygen, then nitrogen, then any.
        let partner = sk
            .bonds
            .iter()
            .enumerate()
            .filter(|&(i, &(x, y))| (x == a || y == a) && r.orders[i] >= 2)
            .map(|(i, &(x, y))| (i, if x == a { y } else { x }))
            .filter(|&(_, b)| r.charges[b] == 0)
            .min_by_key(|&(_, b)| match sk.atomic_numbers[b] {
                8 => 0,
                7 => 1,
                _ => 2,
            });
        if let Some((bond, b)) = partner {
            r.orders[bond] -= 1;
            r.charges[a] += 1;
            r.charges[b] -= 1;
        }
    }
}

/// Which bonds lie on a ring (are not bridges), by an iterative
/// Tarjan low-link walk.
fn ring_bonds(adj: &[Vec<(usize, usize)>], bond_count: usize) -> Vec<bool> {
    let n = adj.len();
    let mut ring = vec![true; bond_count];
    let mut disc = vec![usize::MAX; n];
    let mut low = vec![0; n];
    let mut time = 0;
    for root in 0..n {
        if disc[root] != usize::MAX {
            continue;
        }
        disc[root] = time;
        low[root] = time;
        time += 1;
        // (atom, bond used to enter it, next adjacency position)
        let mut stack = vec![(root, usize::MAX, 0usize)];
        while let Some(&mut (x, via, ref mut pos)) = stack.last_mut() {
            if let Some(&(y, bond)) = adj[x].get(*pos) {
                *pos += 1;
                if bond == via {
                    continue;
                }
                if disc[y] == usize::MAX {
                    disc[y] = time;
                    low[y] = time;
                    time += 1;
                    stack.push((y, bond, 0));
                } else {
                    low[x] = low[x].min(disc[y]);
                }
            } else {
                stack.pop();
                if let Some(&(parent, _, _)) = stack.last() {
                    low[parent] = low[parent].min(low[x]);
                    if low[x] > disc[parent] {
                        ring[via] = false;
                    }
                }
            }
        }
    }
    ring
}

/// Whether `sk` has a hydrogen-free ring nitrogen with three heavy
/// neighbours outside every mobile group: a site that can carry a positive
/// charge without a hydrogen (N-alkylpyridinium).
pub(crate) fn has_ring_onium_site(sk: &Skeleton) -> bool {
    let n = sk.atomic_numbers.len();
    let mut adj = vec![Vec::new(); n];
    for (i, &(a, b)) in sk.bonds.iter().enumerate() {
        adj[a].push((b, i));
        adj[b].push((a, i));
    }
    let ring = ring_bonds(&adj, sk.bonds.len());
    (0..n).any(|a| {
        sk.atomic_numbers[a] == 7
            && sk.hydrogens[a] == 0
            && adj[a].len() == 3
            && adj[a].iter().any(|&(_, bond)| ring[bond])
            && !sk.mobile.iter().any(|g| g.atoms.contains(&a))
    })
}

fn restore_pass(
    sk: &Skeleton,
    excess_budget: u32,
    radicals: Radicals,
    onium: &[(usize, i32)],
    doubles: &[usize],
) -> Option<Restored> {
    let n = sk.atomic_numbers.len();
    let mut adj = vec![Vec::new(); n];
    let mut valence: Vec<u32> = sk.hydrogens.clone();
    for (i, &(a, b)) in sk.bonds.iter().enumerate() {
        adj[a].push((b, i));
        adj[b].push((a, i));
        valence[a] += 1;
        valence[b] += 1;
    }
    let group_neg: i32 = sk.mobile.iter().map(|g| g.negative as i32).sum();
    let mut charges = vec![0; n];
    for &a in &sk.fixed_onium {
        charges[a] = 1;
    }
    for &(a, charge) in onium {
        charges[a] = charge;
    }
    let placed: i32 = charges.iter().sum();
    let mut orders = vec![1; sk.bonds.len()];
    for &bond in doubles {
        if orders[bond] == 1 {
            orders[bond] = 2;
            let (a, b) = sk.bonds[bond];
            valence[a] += 1;
            valence[b] += 1;
        }
    }
    let mut search = Search {
        sk,
        adj,
        orders,
        charges,
        mobile_h: vec![0; n],
        group_h_left: sk.mobile.iter().map(|g| g.hydrogens).collect(),
        group_neg_left: sk.mobile.iter().map(|g| g.negative).collect(),
        free_charge: sk.charge + group_neg - placed,
        valence,
        radicals: vec![0; n],
        excess_budget,
        excess_now: 0,
        allow_radicals: radicals != Radicals::No,
        radicals_on_carbon_only: radicals == Radicals::Carbon,
        steps: 0,
        onium: !onium.is_empty(),
        in_ring: Vec::new(),
        ring_bond: Vec::new(),
    };
    search.ring_bond = ring_bonds(&search.adj, sk.bonds.len());
    search.in_ring = (0..n)
        .map(|a| {
            search.adj[a]
                .iter()
                .any(|&(_, bond)| search.ring_bond[bond])
        })
        .collect();
    if !search.solve() {
        return None;
    }
    let hydrogens = (0..n)
        .map(|a| sk.hydrogens[a] + search.mobile_h[a])
        .collect();
    Some(Restored {
        orders: search.orders,
        charges: search.charges,
        hydrogens,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn skeleton(z: &[u8], h: &[u32], bonds: &[(usize, usize)]) -> Skeleton {
        Skeleton {
            atomic_numbers: z.to_vec(),
            hydrogens: h.to_vec(),
            bonds: bonds.to_vec(),
            mobile: Vec::new(),
            charge: 0,
            stereo_doubles: Vec::new(),
            fixed_onium: Vec::new(),
        }
    }

    #[test]
    fn borate_and_pyridinium_charges_are_separated() {
        // 4-methylpyridine-BF3: B- and N+ with no total charge.
        let inchi = "InChI=1S/C6H7BF3N/c1-6-2-4-11(5-3-6)7(8,9)10/h2-5H,1H3";
        let mol = crate::parse_inchi(inchi).expect("restorable");
        let charge = |symbol: &str| -> i32 {
            mol.atoms()
                .filter(|(_, a)| a.element.symbol() == symbol)
                .map(|(_, a)| i32::from(a.charge))
                .sum()
        };
        assert_eq!((charge("B"), charge("N")), (-1, 1));
    }

    #[test]
    fn benzene_gets_alternating_double_bonds() {
        let ring = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)];
        let r = restore(&skeleton(&[6; 6], &[1; 6], &ring)).unwrap();
        assert_eq!(r.orders.iter().filter(|&&o| o == 2).count(), 3);
    }

    #[test]
    fn nitrile_gets_a_triple_bond() {
        let r = restore(&skeleton(&[6, 6, 7], &[3, 0, 0], &[(0, 1), (1, 2)])).unwrap();
        assert_eq!(r.orders, vec![1, 3]);
    }

    #[test]
    fn mobile_hydrogen_and_charge_are_placed() {
        // Acetate: C1-C2(O3)O4 with (H,3,4) and one proton removed.
        let mut sk = skeleton(&[6, 6, 8, 8], &[3, 0, 0, 0], &[(0, 1), (1, 2), (1, 3)]);
        sk.charge = -1;
        let r = restore(&sk).unwrap();
        assert_eq!(r.charges.iter().sum::<i32>(), -1);
        assert_eq!(r.orders.iter().filter(|&&o| o == 2).count(), 1);
        sk.charge = 0;
        sk.mobile.push(MobileGroup {
            hydrogens: 1,
            negative: 0,
            atoms: vec![2, 3],
        });
        let r = restore(&sk).unwrap();
        assert_eq!(r.hydrogens[2] + r.hydrogens[3], 1);
    }

    #[test]
    fn impossible_skeletons_are_reported() {
        // Two saturated carbons cannot share a fourth bond.
        assert!(restore(&skeleton(&[6, 6], &[4, 4], &[(0, 1)])).is_none());
        // Too many hydrogens for any charge state.
        assert!(restore(&skeleton(&[6], &[5], &[])).is_none());
        // An odd ring of sp2 carbons needs an unpaired electron.
        let ring = [(0, 1), (1, 2), (2, 0)];
        let r = restore(&skeleton(&[6; 3], &[1; 3], &ring)).unwrap();
        assert_eq!(r.orders.iter().filter(|&&o| o == 2).count(), 1);
    }

    #[test]
    fn metals_are_unconstrained_and_take_free_charge() {
        let mut sk = skeleton(&[11], &[0], &[]);
        sk.charge = 1;
        let r = restore(&sk).unwrap();
        assert_eq!(r.charges, vec![1]);
    }
}
