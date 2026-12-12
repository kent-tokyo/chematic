//! General fallback namer (issue #1907).
//!
//! Runs only when the specialised namers in the sibling modules return
//! `NotSupported`, so it never changes a name they already give. It covers
//! molecules built from at most one benzene ring plus saturated acyclic
//! carbon chains, with
//!
//! - principal characteristic groups, in seniority order: carboxylic acid
//!   (or carboxylate anion), amide, alcohol, primary amine;
//! - compound substituent prefixes: branched alkyl (`2-methylpropyl`,
//!   `propan-2-yl`), substituted alkyl (`2-aminoethyl`), substituted phenyl
//!   (`4-(2-methylpropyl)phenyl`), acyl (`acetyl`), acyloxy (`acetyloxy`),
//!   alkoxy, hydroxy, amino, carboxy, carbamoyl and halo;
//! - N-substituted amides (`N-(4-hydroxyphenyl)acetamide`), urea, and 1:1
//!   salts of a monovalent cation with a halide or a carboxylate
//!   (`sodium acetate`).
//!
//! Every heavy atom must be accounted for by some part of the name, or the
//! namer returns `NotSupported` instead of a name that drops atoms.

use crate::helpers::{alkane_stem, halogen_prefix, multiplier, ring_order_traversal};
use crate::{IupacError, MAX_CARBONS, Namer};
use chematic_core::{AtomIdx, BondOrder, Molecule, implicit_hcount};
use std::cell::RefCell;
use std::collections::HashSet;

type R<T> = Result<T, IupacError>;
const NS: IupacError = IupacError::NotSupported;

/// Principal characteristic group classes, in increasing seniority
/// (IUPAC P-41).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Class {
    Amine,
    Alcohol,
    Amide,
    Acid,
}

/// One principal group: its class and the carbon that carries it (for an
/// acid or amide, the carbonyl carbon itself).
#[derive(Debug, Clone, Copy)]
struct Group {
    class: Class,
    carbon: AtomIdx,
}

/// A substituent prefix. `simple` prefixes are cited bare and multiplied
/// with di/tri; compound ones are enclosed and multiplied with bis/tris.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Sub {
    name: String,
    simple: bool,
}

impl Sub {
    fn simple(name: &str) -> Self {
        Self {
            name: name.to_string(),
            simple: true,
        }
    }
}

/// Alphanumerical ordering key of a prefix (P-14.5): letters only, so
/// locants, enclosing marks and hyphens are ignored.
fn alpha_key(name: &str) -> String {
    name.replace("tert-", "")
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .map(|c| c.to_ascii_lowercase())
        .collect()
}

/// Citation order of a prefix: alphanumerical (P-14.5), then the full
/// spelling, so prefixes that differ only in italic parts (`butyl` before
/// `tert-butyl`) still have one fixed order.
fn cite_key(name: &str) -> (String, String) {
    (alpha_key(name), name.to_string())
}

fn enclose(name: &str) -> String {
    if name.contains('[') {
        format!("{{{name}}}")
    } else if name.contains('(') {
        format!("[{name}]")
    } else {
        format!("({name})")
    }
}

/// Order key for a locant string: `N` before numbers, numbers numerically.
fn locant_key(l: &str) -> (u8, usize, String) {
    match l.parse::<usize>() {
        Ok(n) => (1, n, String::new()),
        Err(_) => (0, 0, l.to_string()),
    }
}

/// Spell substituent prefixes: group identical prefixes, cite groups in
/// alphanumerical order. An empty locant string means "no locant".
fn format_prefixes(subs: &[(String, Sub)]) -> R<String> {
    let mut groups: Vec<(Sub, Vec<String>)> = Vec::new();
    for (loc, sub) in subs {
        if let Some(g) = groups.iter_mut().find(|(s, _)| s == sub) {
            g.1.push(loc.clone());
        } else {
            groups.push((sub.clone(), vec![loc.clone()]));
        }
    }
    groups.sort_by_key(|g| cite_key(&g.0.name));
    let mut out = String::new();
    for (sub, mut locs) in groups {
        locs.sort_by_key(|l| locant_key(l));
        let n = locs.len();
        let body = if sub.simple {
            let mult = multiplier(n).ok_or(NS)?;
            if !mult.is_empty() && sub.name.starts_with("tert-") {
                format!("{mult}-{}", sub.name)
            } else {
                format!("{mult}{}", sub.name)
            }
        } else {
            let mult = match n {
                1 => "",
                2 => "bis",
                3 => "tris",
                4 => "tetrakis",
                _ => return Err(NS),
            };
            format!("{mult}{}", enclose(&sub.name))
        };
        let has_locants = locs.iter().any(|l| !l.is_empty());
        if has_locants {
            if locs.iter().any(|l| l.is_empty()) {
                return Err(NS);
            }
            if !out.is_empty() {
                out.push('-');
            }
            out.push_str(&locs.join(","));
            out.push('-');
        }
        out.push_str(&body);
    }
    Ok(out)
}

/// `a` followed by `b`, hyphenated when `b` starts with a locant.
fn join_name(prefixes: &str, parent: &str) -> String {
    if !prefixes.is_empty() && parent.starts_with(|c: char| c.is_ascii_digit()) {
        format!("{prefixes}-{parent}")
    } else {
        format!("{prefixes}{parent}")
    }
}

fn locant_list(locs: &[usize]) -> String {
    locs.iter()
        .map(|l| l.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

/// Name of a monoatomic or simple inorganic ion in a 1:1 salt.
fn cation_name(mol: &Molecule) -> Option<&'static str> {
    if mol.atom_count() != 1 {
        return None;
    }
    let a = mol.atom(AtomIdx(0));
    if a.charge != 1 || a.isotope.is_some() {
        return None;
    }
    match (a.element.atomic_number(), implicit_hcount(mol, AtomIdx(0))) {
        (3, 0) => Some("lithium"),
        (11, 0) => Some("sodium"),
        (19, 0) => Some("potassium"),
        (37, 0) => Some("rubidium"),
        (55, 0) => Some("caesium"),
        (7, 4) => Some("ammonium"),
        _ => None,
    }
}

fn halide_name(mol: &Molecule) -> Option<&'static str> {
    if mol.atom_count() != 1 {
        return None;
    }
    let a = mol.atom(AtomIdx(0));
    if a.charge != -1 || a.isotope.is_some() || implicit_hcount(mol, AtomIdx(0)) != 0 {
        return None;
    }
    match a.element.atomic_number() {
        9 => Some("fluoride"),
        17 => Some("chloride"),
        35 => Some("bromide"),
        53 => Some("iodide"),
        _ => None,
    }
}

/// Name a two-component 1:1 salt of a monovalent cation and a halide or a
/// carboxylate anion (`sodium acetate`, `potassium chloride`).
pub(crate) fn name_salt(mol: &Molecule) -> R<String> {
    let frags = mol.fragments();
    let [a, b] = frags.as_slice() else {
        return Err(NS);
    };
    let (cation, anion) = match (cation_name(a), cation_name(b)) {
        (Some(c), None) => (c, b),
        (None, Some(c)) => (c, a),
        _ => return Err(NS),
    };
    if let Some(h) = halide_name(anion) {
        return Ok(format!("{cation} {h}"));
    }
    let namer = Namer::new(anion);
    let anion_name = General::new(&namer, true)?.name()?;
    if !anion_name.ends_with("ate") {
        return Err(NS);
    }
    Ok(format!("{cation} {anion_name}"))
}

pub(crate) struct General<'n, 'a> {
    namer: &'n Namer<'a>,
    mol: &'a Molecule,
    /// Benzene ring atoms in cyclic order (empty when there is no ring).
    ring: Vec<AtomIdx>,
    ring_set: HashSet<AtomIdx>,
    /// Whether one carboxylate anion is allowed (salt anion).
    anion: bool,
    /// The single ester `(carbonyl C, ester O, alkyl/aryl C)` when the
    /// molecule is named as an ester (`methyl benzoate`).
    ester: Option<(AtomIdx, AtomIdx, AtomIdx)>,
    /// The principal class, set once [`Self::name`] picks it.
    top_cache: std::cell::Cell<Option<Class>>,
    used: RefCell<HashSet<AtomIdx>>,
}

impl<'n, 'a> General<'n, 'a> {
    pub(crate) fn new(namer: &'n Namer<'a>, anion: bool) -> R<Self> {
        let mol = namer.mol;
        if mol.atom_count() == 0 || crate::helpers::count_components(mol) != 1 {
            return Err(NS);
        }
        let mut n_c = 0;
        let mut n_anion = 0;
        for (i, a) in mol.atoms() {
            let an = a.element.atomic_number();
            if !matches!(an, 1 | 6 | 7 | 8 | 9 | 17 | 35 | 53) || a.isotope.is_some() {
                return Err(NS);
            }
            if an == 6 {
                n_c += 1;
            }
            match a.charge {
                0 => {}
                -1 if anion && an == 8 && implicit_hcount(mol, i) == 0 => n_anion += 1,
                _ => return Err(NS),
            }
        }
        if n_c == 0 || n_c > MAX_CARBONS || n_anion != usize::from(anion) {
            return Err(NS);
        }
        let sssr = chematic_perception::find_sssr(mol);
        let rings = sssr.rings();
        let (ring, ring_set) = match rings {
            [] => (Vec::new(), HashSet::new()),
            [r] => {
                let set: HashSet<AtomIdx> = r.iter().copied().collect();
                let benzene = set.len() == 6
                    && set.iter().all(|&i| {
                        let a = mol.atom(i);
                        a.aromatic && a.element.atomic_number() == 6
                    });
                if !benzene {
                    return Err(NS);
                }
                let order = ring_order_traversal(mol, &set);
                if order.len() != 6 {
                    return Err(NS);
                }
                (order, set)
            }
            _ => return Err(NS),
        };
        if mol
            .atoms()
            .any(|(i, a)| a.aromatic && !ring_set.contains(&i))
        {
            return Err(NS);
        }
        let mut g = Self {
            namer,
            mol,
            ring,
            ring_set,
            anion,
            ester: None,
            top_cache: std::cell::Cell::new(None),
            used: RefCell::new(HashSet::new()),
        };
        if !anion {
            g.ester = g.find_ester()?;
        }
        Ok(g)
    }

    /// The ester to name the molecule after: exactly one ester and no
    /// carboxylic acid (an acid outranks it, and the ester becomes an
    /// acyloxy prefix). Several esters are not supported.
    fn find_ester(&self) -> R<Option<(AtomIdx, AtomIdx, AtomIdx)>> {
        let mut esters = Vec::new();
        for (c, _) in self.mol.atoms() {
            if self.an(c) != 6 || self.ring_set.contains(&c) || self.oxo_of(c).is_none() {
                continue;
            }
            if self.acid_oh(c).is_some() {
                return Ok(None);
            }
            for (o, order) in self.heavy(c) {
                if order != BondOrder::Single || self.an(o) != 8 {
                    continue;
                }
                let others: Vec<(AtomIdx, BondOrder)> =
                    self.heavy(o).into_iter().filter(|&(x, _)| x != c).collect();
                if let [(x, BondOrder::Single)] = others[..]
                    && self.an(x) == 6
                    && self.oxo_of(x).is_none()
                {
                    esters.push((c, o, x));
                }
            }
        }
        match esters[..] {
            [] => Ok(None),
            [e] => Ok(Some(e)),
            _ => Err(NS),
        }
    }

    /// Whether the acid parent is spelled as an anion (`-ate`): a salt
    /// anion or an ester.
    fn ate(&self) -> bool {
        self.anion || self.ester.is_some()
    }

    // -------------------------------------------------------------------
    // Atom helpers
    // -------------------------------------------------------------------

    fn an(&self, a: AtomIdx) -> u8 {
        self.mol.atom(a).element.atomic_number()
    }

    fn heavy(&self, a: AtomIdx) -> Vec<(AtomIdx, BondOrder)> {
        self.mol
            .neighbors(a)
            .filter(|(nb, _)| self.an(*nb) != 1)
            .map(|(nb, b)| (nb, self.mol.bond(b).order))
            .collect()
    }

    fn total_h(&self, a: AtomIdx) -> u8 {
        let explicit = self
            .mol
            .neighbors(a)
            .filter(|(nb, _)| self.an(*nb) == 1)
            .count() as u8;
        implicit_hcount(self.mol, a) + explicit
    }

    fn mark(&self, a: AtomIdx) {
        self.used.borrow_mut().insert(a);
    }

    /// A terminal oxygen double-bonded to `c`.
    fn oxo_of(&self, c: AtomIdx) -> Option<AtomIdx> {
        self.heavy(c).into_iter().find_map(|(nb, o)| {
            (o == BondOrder::Double
                && self.an(nb) == 8
                && self.mol.atom(nb).charge == 0
                && self.heavy(nb).len() == 1)
                .then_some(nb)
        })
    }

    /// Carbon with only single bonds, not aromatic.
    fn is_sp3_carbon(&self, c: AtomIdx) -> bool {
        self.an(c) == 6
            && !self.ring_set.contains(&c)
            && self.heavy(c).iter().all(|&(_, o)| o == BondOrder::Single)
    }

    /// Acid carbon: `C(=O)OH` (or `C(=O)[O-]` in anion mode) with at most
    /// one other heavy neighbour, a carbon. Returns the hydroxy oxygen.
    fn acid_oh(&self, c: AtomIdx) -> Option<AtomIdx> {
        if self.an(c) != 6 || self.ring_set.contains(&c) {
            return None;
        }
        let oxo = self.oxo_of(c)?;
        let heavy = self.heavy(c);
        let oh = heavy.iter().find_map(|&(nb, o)| {
            if self.ester.is_some_and(|(ec, eo, _)| ec == c && eo == nb) {
                return Some(nb);
            }
            let a = self.mol.atom(nb);
            let ok = o == BondOrder::Single
                && self.an(nb) == 8
                && self.heavy(nb).len() == 1
                && ((a.charge == 0 && self.total_h(nb) == 1)
                    || (self.anion && a.charge == -1 && self.total_h(nb) == 0));
            ok.then_some(nb)
        })?;
        let others: Vec<(AtomIdx, BondOrder)> = heavy
            .iter()
            .copied()
            .filter(|&(nb, _)| nb != oxo && nb != oh)
            .collect();
        match others.as_slice() {
            [] => Some(oh),
            [(nb, BondOrder::Single)] if self.an(*nb) == 6 => Some(oh),
            _ => None,
        }
    }

    /// Amide carbon: `C(=O)N` with the nitrogen neutral, saturated and
    /// carrying only carbons (no second carbonyl). Returns the nitrogen.
    fn amide_n(&self, c: AtomIdx) -> Option<AtomIdx> {
        if self.an(c) != 6 || self.ring_set.contains(&c) {
            return None;
        }
        let oxo = self.oxo_of(c)?;
        let heavy = self.heavy(c);
        let ns: Vec<AtomIdx> = heavy
            .iter()
            .filter(|&&(nb, o)| self.an(nb) == 7 && o == BondOrder::Single)
            .map(|&(nb, _)| nb)
            .collect();
        let [n] = ns[..] else { return None };
        let na = self.mol.atom(n);
        if na.charge != 0 || na.aromatic {
            return None;
        }
        let n_ok = self.heavy(n).iter().all(|&(nb, o)| {
            o == BondOrder::Single && self.an(nb) == 6 && (nb == c || self.oxo_of(nb).is_none())
        });
        if !n_ok {
            return None;
        }
        let others: Vec<(AtomIdx, BondOrder)> = heavy
            .iter()
            .copied()
            .filter(|&(nb, _)| nb != oxo && nb != n)
            .collect();
        match others.as_slice() {
            [] => Some(n),
            [(nb, BondOrder::Single)] if self.an(*nb) == 6 => Some(n),
            _ => None,
        }
    }

    /// Hydroxy oxygen of an alcohol/phenol: `C-OH`, the carbon not a
    /// carbonyl carbon.
    fn alcohol_carbon(&self, o: AtomIdx) -> Option<AtomIdx> {
        if self.an(o) != 8 || self.mol.atom(o).charge != 0 || self.total_h(o) != 1 {
            return None;
        }
        let [(c, BondOrder::Single)] = self.heavy(o)[..] else {
            return None;
        };
        (self.an(c) == 6 && self.oxo_of(c).is_none()).then_some(c)
    }

    /// Nitrogen of a primary amine: `C-NH2`, the carbon not a carbonyl.
    fn amine_carbon(&self, n: AtomIdx) -> Option<AtomIdx> {
        let a = self.mol.atom(n);
        if self.an(n) != 7 || a.charge != 0 || a.aromatic || self.total_h(n) != 2 {
            return None;
        }
        let [(c, BondOrder::Single)] = self.heavy(n)[..] else {
            return None;
        };
        (self.an(c) == 6 && self.oxo_of(c).is_none()).then_some(c)
    }

    /// Carbonyl carbon that is neither acid, amide nor ester carbon
    /// (aldehyde/ketone), or an ester carbon.
    fn other_carbonyls(&self) -> (bool, bool) {
        let mut ester = false;
        let mut oxo = false;
        for (c, _) in self.mol.atoms() {
            if self.an(c) != 6 || self.oxo_of(c).is_none() {
                continue;
            }
            if self.acid_oh(c).is_some() || self.amide_n(c).is_some() {
                continue;
            }
            let has_ether_o = self
                .heavy(c)
                .iter()
                .any(|&(nb, o)| o == BondOrder::Single && self.an(nb) == 8);
            if has_ether_o {
                ester = true;
            } else {
                oxo = true;
            }
        }
        (ester, oxo)
    }

    fn groups(&self) -> Vec<Group> {
        let mut out = Vec::new();
        for (a, _) in self.mol.atoms() {
            if self.acid_oh(a).is_some() {
                out.push(Group {
                    class: Class::Acid,
                    carbon: a,
                });
            } else if self.amide_n(a).is_some() {
                out.push(Group {
                    class: Class::Amide,
                    carbon: a,
                });
            } else if let Some(c) = self.alcohol_carbon(a) {
                out.push(Group {
                    class: Class::Alcohol,
                    carbon: c,
                });
            } else if let Some(c) = self.amine_carbon(a) {
                out.push(Group {
                    class: Class::Amine,
                    carbon: c,
                });
            }
        }
        out
    }

    /// Whether a group sits directly on the ring (benzoic acid, phenol).
    fn on_ring(&self, g: &Group) -> bool {
        match g.class {
            Class::Acid | Class::Amide => self
                .heavy(g.carbon)
                .iter()
                .any(|(nb, _)| self.ring_set.contains(nb)),
            Class::Alcohol | Class::Amine => self.ring_set.contains(&g.carbon),
        }
    }

    // -------------------------------------------------------------------
    // Entry point
    // -------------------------------------------------------------------

    pub(crate) fn name(&self) -> R<String> {
        if let Some(name) = self.urea()? {
            return Ok(name);
        }
        let groups = self.groups();
        let top = groups.iter().map(|g| g.class).max();
        self.top_cache.set(top);
        let (ester, oxo) = self.other_carbonyls();
        // Esters outrank amides and alcohols; aldehydes and ketones outrank
        // alcohols and amines. This namer spells neither as the parent.
        if ester && top != Some(Class::Acid) {
            return Err(NS);
        }
        if oxo && top < Some(Class::Amide) {
            return Err(NS);
        }
        // Acid anions (salts) are named only when the carboxylate is the
        // principal group.
        if self.anion && top != Some(Class::Acid) {
            return Err(NS);
        }
        let principal: Vec<Group> = groups
            .iter()
            .copied()
            .filter(|g| Some(g.class) == top)
            .collect();
        let n_ring = principal.iter().filter(|g| self.on_ring(g)).count();
        let n_chain = principal.len() - n_ring;
        let name = if !self.ring.is_empty() && (principal.is_empty() || n_ring >= n_chain.max(1)) {
            let on_ring: Vec<Group> = principal
                .iter()
                .copied()
                .filter(|g| self.on_ring(g))
                .collect();
            self.ring_parent(&on_ring, top)?
        } else {
            let on_chain: Vec<Group> = principal
                .iter()
                .copied()
                .filter(|g| !self.on_ring(g))
                .collect();
            self.chain_parent(&on_chain, top)?
        };
        let name = match self.ester {
            Some((_, o, x)) => {
                if top != Some(Class::Acid) {
                    return Err(NS);
                }
                let alkyl = self.sub(o, x)?;
                format!("{} {name}", alkyl.name)
            }
            None => name,
        };
        let all_heavy = self
            .mol
            .atoms()
            .filter(|(_, a)| a.element.atomic_number() != 1)
            .count();
        if self.used.borrow().len() != all_heavy {
            return Err(NS);
        }
        Ok(name)
    }

    /// `NC(N)=O` exactly: urea. Any other molecule with a urea carbon is
    /// not supported.
    fn urea(&self) -> R<Option<String>> {
        for (c, _) in self.mol.atoms() {
            if self.an(c) != 6 || self.oxo_of(c).is_none() {
                continue;
            }
            let ns = self
                .heavy(c)
                .iter()
                .filter(|&&(nb, o)| self.an(nb) == 7 && o == BondOrder::Single)
                .count();
            if ns < 2 {
                continue;
            }
            let heavy = self.heavy(c);
            let plain = heavy.len() == 3
                && heavy.iter().all(|&(nb, _)| {
                    self.heavy(nb).len() == 1
                        && self.mol.atom(nb).charge == 0
                        && (self.an(nb) == 8 || self.total_h(nb) == 2)
                });
            let all_heavy = self
                .mol
                .atoms()
                .filter(|(_, a)| a.element.atomic_number() != 1)
                .count();
            return if plain && all_heavy == 4 {
                for (a, _) in self.mol.atoms() {
                    self.mark(a);
                }
                Ok(Some("urea".into()))
            } else {
                Err(NS)
            };
        }
        Ok(None)
    }

    // -------------------------------------------------------------------
    // Ring parent
    // -------------------------------------------------------------------

    /// The single non-ring heavy atom on each ring position (single bond).
    fn ring_attachments(&self) -> R<Vec<Option<AtomIdx>>> {
        let mol = self.mol;
        let mut attach: Vec<Option<AtomIdx>> = Vec::with_capacity(6);
        for &r in &self.ring {
            let outs: Vec<AtomIdx> = self
                .heavy(r)
                .iter()
                .filter(|(nb, _)| !self.ring_set.contains(nb))
                .map(|&(nb, _)| nb)
                .collect();
            match outs[..] {
                [] => attach.push(None),
                [x] => {
                    if mol.bond_between(r, x).map(|(b, _)| mol.bond(b).order)
                        != Some(BondOrder::Single)
                    {
                        return Err(NS);
                    }
                    attach.push(Some(x));
                }
                _ => return Err(NS),
            }
        }
        Ok(attach)
    }

    /// Mark the suffix atoms of a principal acid/amide carbon `x`; returns
    /// the amide nitrogen for an amide.
    fn mark_carbonyl_group(&self, x: AtomIdx, top: Option<Class>) -> R<Option<AtomIdx>> {
        self.mark(x);
        match top {
            Some(Class::Acid) => {
                self.mark(self.acid_oh(x).ok_or(NS)?);
                self.mark(self.oxo_of(x).ok_or(NS)?);
                Ok(None)
            }
            Some(Class::Amide) => {
                let n = self.amide_n(x).ok_or(NS)?;
                self.mark(n);
                self.mark(self.oxo_of(x).ok_or(NS)?);
                Ok(Some(n))
            }
            _ => Ok(None),
        }
    }

    /// Lowest locants for principal groups, then for all substituents, then
    /// for the prefix cited first (P-31.1.4). Returns ring-position -> locant.
    fn best_ring_numbering(
        is_principal: &[bool; 6],
        attach: &[Option<AtomIdx>],
        prefixes: &[Option<Sub>],
    ) -> R<Vec<usize>> {
        let mut best: Option<(RingKey, Vec<usize>)> = None;
        for start in 0..6 {
            for rev in [false, true] {
                let loc_of: Vec<usize> = (0..6)
                    .map(|i| {
                        let d = if rev {
                            (start + 6 - i) % 6
                        } else {
                            (i + 6 - start) % 6
                        };
                        d + 1
                    })
                    .collect();
                let sorted = |keep: &dyn Fn(usize) -> bool| {
                    let mut v: Vec<usize> =
                        (0..6).filter(|&i| keep(i)).map(|i| loc_of[i]).collect();
                    v.sort_unstable();
                    v
                };
                let p_locs = sorted(&|i| is_principal[i]);
                let all = sorted(&|i| attach[i].is_some());
                let mut cited: Vec<((String, String), usize)> = (0..6)
                    .filter_map(|i| prefixes[i].as_ref().map(|s| (cite_key(&s.name), loc_of[i])))
                    .collect();
                cited.sort();
                let cited: Vec<usize> = cited.into_iter().map(|(_, l)| l).collect();
                let key = (p_locs, all, cited);
                if best.as_ref().is_none_or(|(b, _)| key < *b) {
                    best = Some((key, loc_of));
                }
            }
        }
        best.map(|(_, l)| l).ok_or(NS)
    }

    /// Parent name of a benzene ring carrying `k` principal groups.
    fn ring_parent_name(&self, top: Option<Class>, k: usize, p_locs: &[usize]) -> R<String> {
        let anion = self.ate();
        let multiplied = |suffix: &str| -> R<String> {
            Ok(format!(
                "benzene-{}-{}{suffix}",
                locant_list(p_locs),
                multiplier(k).ok_or(NS)?
            ))
        };
        match (top, k) {
            (_, 0) => Ok("benzene".into()),
            (Some(Class::Acid), 1) => Ok(if anion { "benzoate" } else { "benzoic acid" }.into()),
            (Some(Class::Acid), _) if !anion => multiplied("carboxylic acid"),
            (Some(Class::Amide), 1) => Ok("benzamide".into()),
            (Some(Class::Alcohol), 1) => Ok("phenol".into()),
            (Some(Class::Amine), 1) => Ok("aniline".into()),
            (Some(Class::Alcohol), _) => multiplied("ol"),
            (Some(Class::Amine), _) => multiplied("amine"),
            _ => Err(NS),
        }
    }

    fn ring_parent(&self, principal: &[Group], top: Option<Class>) -> R<String> {
        for &r in &self.ring {
            self.mark(r);
        }
        let attach = self.ring_attachments()?;
        // For each ring position: is it a principal group, and otherwise
        // which prefix does it carry.
        let mut is_principal = [false; 6];
        let mut prefixes: Vec<Option<Sub>> = vec![None; 6];
        let mut amide_n = None;
        for (i, &r) in self.ring.iter().enumerate() {
            let Some(x) = attach[i] else { continue };
            let principal_here = principal.iter().any(|g| match g.class {
                Class::Acid | Class::Amide => g.carbon == x,
                Class::Alcohol | Class::Amine => g.carbon == r,
            });
            if principal_here {
                is_principal[i] = true;
                if let Some(n) = self.mark_carbonyl_group(x, top)? {
                    amide_n = Some((x, n));
                }
            } else {
                prefixes[i] = Some(self.sub(r, x)?);
            }
        }
        let k = is_principal.iter().filter(|&&p| p).count();
        let n_attached = attach.iter().filter(|a| a.is_some()).count();
        let loc_of = Self::best_ring_numbering(&is_principal, &attach, &prefixes)?;
        let mut p_locs: Vec<usize> = (0..6)
            .filter(|&i| is_principal[i])
            .map(|i| loc_of[i])
            .collect();
        p_locs.sort_unstable();

        let mut subs: Vec<(String, Sub)> = Vec::new();
        for (i, prefix) in prefixes.iter().enumerate() {
            if let Some(s) = prefix {
                let loc = if n_attached == 1 {
                    String::new()
                } else {
                    loc_of[i].to_string()
                };
                subs.push((loc, s.clone()));
            }
        }
        if let Some((c, n)) = amide_n {
            self.push_n_substituents(c, n, &mut subs)?;
        }
        let parent = self.ring_parent_name(top, k, &p_locs)?;
        Ok(join_name(&format_prefixes(&subs)?, &parent))
    }

    /// `N`-locant prefixes for the carbons on amide nitrogen `n`.
    fn push_n_substituents(&self, c: AtomIdx, n: AtomIdx, subs: &mut Vec<(String, Sub)>) -> R<()> {
        for (nb, _) in self.heavy(n) {
            if nb != c {
                subs.push(("N".into(), self.sub(n, nb)?));
            }
        }
        Ok(())
    }

    // -------------------------------------------------------------------
    // Chain parent
    // -------------------------------------------------------------------

    /// Carbons that can be in a principal chain: saturated acyclic carbons,
    /// the carbonyl carbons of principal acid/amide groups and, under an
    /// acid/amide parent, ketone and aldehyde carbons (cited as `oxo`).
    fn chain_carbons(&self, principal: &[Group], top: Option<Class>) -> HashSet<AtomIdx> {
        self.mol
            .atoms()
            .map(|(i, _)| i)
            .filter(|&c| {
                self.is_sp3_carbon(c)
                    || principal
                        .iter()
                        .any(|g| g.carbon == c && matches!(g.class, Class::Acid | Class::Amide))
                    || (matches!(top, Some(Class::Acid | Class::Amide)) && self.is_oxo_carbon(c))
            })
            .collect()
    }

    /// An acyclic carbonyl carbon whose other heavy neighbours are all
    /// single-bonded carbons: a ketone or aldehyde carbon. On a chain it is
    /// cited as `oxo` (P-64.6): `4-oxo-4-phenylbutanoic acid`, not
    /// `3-benzoylpropanoic acid`, since the chain must be the longest.
    fn is_oxo_carbon(&self, c: AtomIdx) -> bool {
        let Some(oxo) = self.oxo_of(c) else {
            return false;
        };
        self.an(c) == 6
            && self.mol.atom(c).charge == 0
            && !self.ring_set.contains(&c)
            && self
                .heavy(c)
                .into_iter()
                .filter(|&(nb, _)| nb != oxo)
                .all(|(nb, o)| o == BondOrder::Single && self.an(nb) == 6)
    }

    fn chain_parent(&self, principal: &[Group], top: Option<Class>) -> R<String> {
        let carbons = self.chain_carbons(principal, top);
        if carbons.is_empty() {
            return Err(NS);
        }
        let pset: HashSet<AtomIdx> = principal.iter().map(|g| g.carbon).collect();
        // Acid/amide carbonyl carbons must end the chain.
        let terminal_only = matches!(top, Some(Class::Acid | Class::Amide));
        // Enumerate every simple path (both directions) in the carbon tree,
        // keeping every path that ties for the best key.
        let mut best: Option<(ChainKey, Vec<Vec<AtomIdx>>)> = None;
        let mut nodes: Vec<AtomIdx> = carbons.iter().copied().collect();
        nodes.sort_unstable();
        for &s in &nodes {
            let mut stack: Vec<Vec<AtomIdx>> = vec![vec![s]];
            while let Some(path) = stack.pop() {
                let last = *path.last().ok_or(NS)?;
                if let Some(key) = self.chain_key(&path, &pset, terminal_only) {
                    match &mut best {
                        Some((b, paths)) if key == *b => paths.push(path.clone()),
                        Some((b, _)) if key > *b => {}
                        _ => best = Some((key, vec![path.clone()])),
                    }
                }
                for (nb, o) in self.heavy(last) {
                    if o == BondOrder::Single && carbons.contains(&nb) && !path.contains(&nb) {
                        let mut p = path.clone();
                        p.push(nb);
                        stack.push(p);
                    }
                }
            }
        }
        let (_, tied) = best.ok_or(NS)?;
        // Every principal group must be on the chain.
        if !tied
            .iter()
            .all(|chain| pset.iter().all(|c| chain.contains(c)))
        {
            return Err(NS);
        }
        // Paths that tie on the structural key are told apart by the
        // prefix cited first getting the lowest locant (P-31.1.4.3.4), then
        // by the name itself, so the result never depends on atom order.
        // Each trial naming starts from the same set of named atoms.
        let used_before = self.used.borrow().clone();
        let mut named: Vec<(NameKey, Vec<AtomIdx>)> = Vec::new();
        for chain in tied {
            *self.used.borrow_mut() = used_before.clone();
            let (name, cited) = self.name_chain_keyed(&chain, principal, top)?;
            named.push(((cited, name), chain));
        }
        let best_key = named.iter().map(|(k, _)| k).min().ok_or(NS)?.clone();
        let winners: Vec<Vec<AtomIdx>> = named
            .into_iter()
            .filter(|(k, _)| *k == best_key)
            .map(|(_, c)| c)
            .collect();
        *self.used.borrow_mut() = used_before;
        let (name, _) = self.name_chain_keyed(&winners[0], principal, top)?;
        // Report every numbering that gives this name, so stereodescriptors
        // pick theirs by the CIP rules rather than by atom order.
        self.namer.record_numberings(&winners);
        Ok(name)
    }

    /// Selection key for a candidate principal chain (smaller is better):
    /// most principal groups, longest, lowest principal locants, most
    /// substituents, lowest substituent locants (P-44.1, P-44.3, P-31.1.4).
    fn chain_key(
        &self,
        path: &[AtomIdx],
        pset: &HashSet<AtomIdx>,
        terminal_only: bool,
    ) -> Option<ChainKey> {
        if terminal_only {
            for (i, c) in path.iter().enumerate() {
                if pset.contains(c) && i != 0 && i != path.len() - 1 {
                    return None;
                }
            }
        }
        // A carbon can carry several principal groups (gem-diols).
        let p_locs: Vec<usize> = path
            .iter()
            .enumerate()
            .flat_map(|(i, c)| std::iter::repeat_n(i + 1, self.group_count(*c)))
            .collect();
        let n_principal = p_locs.len();
        let mut s_locs: Vec<usize> = Vec::new();
        for (i, &c) in path.iter().enumerate() {
            for (nb, _) in self.heavy(c) {
                if path.contains(&nb) {
                    continue;
                }
                // Heteroatoms of a principal group on this chain carbon are
                // part of the suffix, not substituents.
                if pset.contains(&c) && self.is_group_atom(c, nb) {
                    continue;
                }
                s_locs.push(i + 1);
            }
        }
        Some((
            std::cmp::Reverse(n_principal),
            std::cmp::Reverse(path.len()),
            p_locs,
            std::cmp::Reverse(s_locs.len()),
            s_locs,
        ))
    }

    /// Number of principal alcohol/amine groups on carbon `c` (0 or more);
    /// an acid or amide carbon counts once.
    fn group_count(&self, c: AtomIdx) -> usize {
        let top = self.top_cache.get();
        match top {
            Some(Class::Alcohol) => self
                .heavy(c)
                .iter()
                .filter(|(o, _)| self.alcohol_carbon(*o) == Some(c))
                .count(),
            Some(Class::Amine) => self
                .heavy(c)
                .iter()
                .filter(|(n, _)| self.amine_carbon(*n) == Some(c))
                .count(),
            Some(Class::Acid) => usize::from(self.acid_oh(c).is_some()),
            Some(Class::Amide) => usize::from(self.amide_n(c).is_some()),
            None => 0,
        }
    }

    /// Whether `x` (a neighbour of principal carbon `c`) is part of the
    /// principal group's suffix: the `=O`/`-OH` of an acid, the `=O`/`N` of
    /// an amide, or the `-OH`/`-NH2` of an alcohol/amine.
    fn is_group_atom(&self, c: AtomIdx, x: AtomIdx) -> bool {
        Some(x) == self.oxo_of(c)
            || Some(x) == self.acid_oh(c)
            || Some(x) == self.amide_n(c)
            || self.alcohol_carbon(x) == Some(c)
            || self.amine_carbon(x) == Some(c)
    }

    /// Whether `nb` on principal chain carbon `c` belongs to the suffix of
    /// the principal group (class `top`) rather than being a prefix.
    fn is_suffix_atom(&self, c: AtomIdx, nb: AtomIdx, top: Option<Class>) -> bool {
        match top {
            Some(Class::Acid) => Some(nb) == self.oxo_of(c) || Some(nb) == self.acid_oh(c),
            Some(Class::Amide) => Some(nb) == self.amide_n(c) || Some(nb) == self.oxo_of(c),
            Some(Class::Alcohol) => self.alcohol_carbon(nb) == Some(c),
            Some(Class::Amine) => self.amine_carbon(nb) == Some(c),
            None => false,
        }
    }

    /// Retained C1/C2 parents and methane take no locants (only one carbon
    /// can carry a substituent, apart from N), but only when a single kind
    /// of prefix sits there (`chloroacetic acid`); with two kinds the
    /// locants stay (`2-hydroxy-2-phenylacetic acid`), and methane refuses.
    fn drop_chain_locants(subs: &mut [(String, Sub)], n: usize, retained: bool) -> R<()> {
        if !retained && n != 1 {
            return Ok(());
        }
        let kinds: HashSet<&str> = subs
            .iter()
            .filter(|(loc, _)| loc != "N")
            .map(|(_, s)| s.name.as_str())
            .collect();
        if kinds.len() > 1 {
            return if n == 1 { Err(NS) } else { Ok(()) };
        }
        for (loc, _) in subs.iter_mut() {
            if loc != "N" {
                loc.clear();
            }
        }
        Ok(())
    }

    /// Parent name of an `n`-carbon chain with principal locants `p_locs`.
    fn chain_parent_name(&self, top: Option<Class>, n: usize, p_locs: &[usize]) -> R<String> {
        let k = p_locs.len();
        let stem = alkane_stem(n);
        let anion = self.ate();
        Ok(match top {
            Some(Class::Acid) if k == 1 => match (n, anion) {
                (1, false) => "formic acid".into(),
                (1, true) => "formate".into(),
                (2, false) => "acetic acid".into(),
                (2, true) => "acetate".into(),
                (_, false) => format!("{stem}anoic acid"),
                (_, true) => format!("{stem}anoate"),
            },
            Some(Class::Amide) if k == 1 => match n {
                1 => "formamide".into(),
                2 => "acetamide".into(),
                _ => format!("{stem}anamide"),
            },
            Some(Class::Alcohol | Class::Amine) => {
                let suffix = if top == Some(Class::Alcohol) {
                    "ol"
                } else {
                    "amine"
                };
                if n == 1 {
                    format!("methan{suffix}")
                } else if k == 1 {
                    format!("{stem}an-{}-{suffix}", p_locs[0])
                } else {
                    format!(
                        "{stem}ane-{}-{}{suffix}",
                        locant_list(p_locs),
                        multiplier(k).ok_or(NS)?
                    )
                }
            }
            None => format!("{stem}ane"),
            _ => return Err(NS),
        })
    }

    /// Name the molecule on parent chain `chain`, and return the locants
    /// of its prefixes in citation order (the tie-break of P-31.1.4.3.4).
    fn name_chain_keyed(
        &self,
        chain: &[AtomIdx],
        principal: &[Group],
        top: Option<Class>,
    ) -> R<(String, Vec<usize>)> {
        let n = chain.len();
        let pset: HashSet<AtomIdx> = principal.iter().map(|g| g.carbon).collect();
        for &c in chain {
            self.mark(c);
        }
        let mut subs: Vec<(String, Sub)> = Vec::new();
        let mut p_locs: Vec<usize> = Vec::new();
        let mut amide_n = None;
        for (i, &c) in chain.iter().enumerate() {
            for (nb, o) in self.heavy(c) {
                if chain.contains(&nb) {
                    continue;
                }
                if pset.contains(&c) && self.is_suffix_atom(c, nb, top) {
                    if top == Some(Class::Amide) && self.an(nb) == 7 {
                        amide_n = Some((c, nb));
                    }
                    self.mark(nb);
                    continue;
                }
                if !pset.contains(&c) && Some(nb) == self.oxo_of(c) {
                    self.mark(nb);
                    subs.push(((i + 1).to_string(), Sub::simple("oxo")));
                    continue;
                }
                if o != BondOrder::Single {
                    return Err(NS);
                }
                subs.push(((i + 1).to_string(), self.sub(c, nb)?));
            }
            if pset.contains(&c) {
                let count = match top {
                    Some(Class::Alcohol | Class::Amine) => {
                        principal.iter().filter(|g| g.carbon == c).count()
                    }
                    _ => 1,
                };
                p_locs.extend(std::iter::repeat_n(i + 1, count));
            }
        }
        if let Some((c, nn)) = amide_n {
            self.push_n_substituents(c, nn, &mut subs)?;
        }
        let retained =
            matches!(top, Some(Class::Acid | Class::Amide)) && n <= 2 && p_locs.len() == 1;
        Self::drop_chain_locants(&mut subs, n, retained)?;
        let parent = self.chain_parent_name(top, n, &p_locs)?;
        let mut cited: Vec<((String, String), usize)> = subs
            .iter()
            .filter_map(|(loc, s)| loc.parse().ok().map(|l| (cite_key(&s.name), l)))
            .collect();
        cited.sort();
        let cited = cited.into_iter().map(|(_, l)| l).collect();
        Ok((join_name(&format_prefixes(&subs)?, &parent), cited))
    }

    // -------------------------------------------------------------------
    // Substituent prefixes
    // -------------------------------------------------------------------

    /// Name the substituent that starts at `first`, attached to `from`.
    fn sub(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let mol = self.mol;
        let atom = mol.atom(first);
        if atom.charge != 0 {
            return Err(NS);
        }
        let heavy = self.heavy(first);
        let rest: Vec<(AtomIdx, BondOrder)> = heavy
            .iter()
            .copied()
            .filter(|&(nb, _)| nb != from)
            .collect();
        match self.an(first) {
            an @ (9 | 17 | 35 | 53) => {
                if !rest.is_empty() {
                    return Err(NS);
                }
                self.mark(first);
                Ok(Sub::simple(halogen_prefix(an).ok_or(NS)?))
            }
            8 => {
                self.mark(first);
                match rest[..] {
                    [] if self.total_h(first) == 1 => Ok(Sub::simple("hydroxy")),
                    [(x, BondOrder::Single)] if self.an(x) == 6 => self.oxy_sub(first, x),
                    _ => Err(NS),
                }
            }
            7 => {
                if rest.is_empty() && self.total_h(first) == 2 && !atom.aromatic {
                    self.mark(first);
                    Ok(Sub::simple("amino"))
                } else {
                    Err(NS)
                }
            }
            6 if self.ring_set.contains(&first) => self.aryl(from, first),
            6 if self.oxo_of(first).is_some() => self.carbonyl_sub(from, first),
            6 if self.is_sp3_carbon(first) => self.alkyl(from, first),
            _ => Err(NS),
        }
    }

    /// `-O-x` prefix: acyloxy, (substituted) phenoxy or alkoxy.
    fn oxy_sub(&self, o: AtomIdx, x: AtomIdx) -> R<Sub> {
        if self.oxo_of(x).is_some() {
            let acyl = self.acyl(o, x)?;
            return Ok(Sub {
                name: format!("{acyl}oxy"),
                simple: false,
            });
        }
        if self.ring_set.contains(&x) {
            let aryl = self.aryl(o, x)?;
            let name = aryl.name.strip_suffix("phenyl").ok_or(NS)?.to_string() + "phenoxy";
            return Ok(Sub {
                name,
                simple: aryl.simple,
            });
        }
        let alkyl = self.sub(o, x)?;
        Ok(match alkyl.name.as_str() {
            "methyl" | "ethyl" | "propyl" | "butyl" => Sub {
                name: alkyl.name.replace("yl", "oxy"),
                simple: true,
            },
            _ => Sub {
                name: format!("{}oxy", enclose(&alkyl.name)),
                simple: false,
            },
        })
    }

    /// Prefix for a carbonyl carbon: carboxy, carbamoyl, or acyl.
    fn carbonyl_sub(&self, from: AtomIdx, c: AtomIdx) -> R<Sub> {
        let oxo = self.oxo_of(c).ok_or(NS)?;
        if let Some(oh) = self.acid_oh(c) {
            if self.mol.atom(oh).charge != 0 {
                return Err(NS);
            }
            for a in [c, oh, oxo] {
                self.mark(a);
            }
            return Ok(Sub::simple("carboxy"));
        }
        if let Some(n) = self.amide_n(c)
            && self.total_h(n) == 2
        {
            for a in [c, n, oxo] {
                self.mark(a);
            }
            return Ok(Sub::simple("carbamoyl"));
        }
        Ok(Sub::simple(&self.acyl(from, c)?))
    }

    /// Acyl group name of carbonyl carbon `c` attached to `from`: formyl,
    /// acetyl, propanoyl..., benzoyl.
    fn acyl(&self, from: AtomIdx, c: AtomIdx) -> R<String> {
        let oxo = self.oxo_of(c).ok_or(NS)?;
        let rest: Vec<(AtomIdx, BondOrder)> = self
            .heavy(c)
            .into_iter()
            .filter(|&(nb, _)| nb != from && nb != oxo)
            .collect();
        self.mark(c);
        self.mark(oxo);
        match rest[..] {
            [] => Ok("formyl".into()),
            [(r, BondOrder::Single)] if self.ring_set.contains(&r) => {
                let aryl = self.aryl(c, r)?;
                if aryl.name != "phenyl" {
                    return Err(NS);
                }
                Ok("benzoyl".into())
            }
            [(r, BondOrder::Single)] if self.is_sp3_carbon(r) => {
                // Unbranched saturated alkyl only.
                let mut len = 1;
                let (mut prev, mut cur) = (c, r);
                loop {
                    self.mark(cur);
                    let next: Vec<AtomIdx> = self
                        .heavy(cur)
                        .into_iter()
                        .filter(|&(nb, _)| nb != prev)
                        .map(|(nb, _)| nb)
                        .collect();
                    match next[..] {
                        [] => break,
                        [nx] if self.is_sp3_carbon(nx) => {
                            len += 1;
                            prev = cur;
                            cur = nx;
                        }
                        _ => return Err(NS),
                    }
                }
                Ok(match len + 1 {
                    2 => "acetyl".into(),
                    n if n <= MAX_CARBONS => format!("{}anoyl", alkane_stem(n)),
                    _ => return Err(NS),
                })
            }
            _ => Err(NS),
        }
    }

    /// Substituted phenyl attached at ring atom `first` (locant 1).
    fn aryl(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let pos = self.ring.iter().position(|&r| r == first).ok_or(NS)?;
        for &r in &self.ring {
            self.mark(r);
        }
        let mut per_atom: Vec<Option<Sub>> = vec![None; 6];
        for (i, &r) in self.ring.iter().enumerate() {
            let outs: Vec<(AtomIdx, BondOrder)> = self
                .heavy(r)
                .into_iter()
                .filter(|(nb, _)| !self.ring_set.contains(nb) && *nb != from)
                .collect();
            match outs[..] {
                [] => {}
                [(x, BondOrder::Single)] if i != pos => per_atom[i] = Some(self.sub(r, x)?),
                _ => return Err(NS),
            }
        }
        let mut best: Option<(ArylKey, Vec<(String, Sub)>)> = None;
        for rev in [false, true] {
            let loc = |i: usize| {
                let d = if rev {
                    (pos + 6 - i) % 6
                } else {
                    (i + 6 - pos) % 6
                };
                d + 1
            };
            let mut locs: Vec<usize> = (0..6).filter(|&i| per_atom[i].is_some()).map(loc).collect();
            locs.sort_unstable();
            let mut cited: Vec<((String, String), usize)> = (0..6)
                .filter_map(|i| per_atom[i].as_ref().map(|s| (cite_key(&s.name), loc(i))))
                .collect();
            cited.sort();
            let key = (locs, cited.into_iter().map(|(_, l)| l).collect());
            let subs: Vec<(String, Sub)> = (0..6)
                .filter_map(|i| {
                    per_atom[i]
                        .as_ref()
                        .map(|s| (loc(i).to_string(), s.clone()))
                })
                .collect();
            if best.as_ref().is_none_or(|(b, _)| key < *b) {
                best = Some((key, subs));
            }
        }
        let (_, subs) = best.ok_or(NS)?;
        if subs.is_empty() {
            return Ok(Sub::simple("phenyl"));
        }
        Ok(Sub {
            name: join_name(&format_prefixes(&subs)?, "phenyl"),
            simple: false,
        })
    }

    /// Saturated (substituted) alkyl group starting at `first`. The chain
    /// is the longest one through `first`; the free valence gets the
    /// lowest locant, then the substituents (P-29.2, P-31.1.4).
    /// Every candidate chain through `first` in its saturated carbon tree
    /// (not passing `from`), in both directions.
    fn alkyl_candidates(&self, from: AtomIdx, first: AtomIdx) -> Vec<Vec<AtomIdx>> {
        let mut tree: HashSet<AtomIdx> = HashSet::new();
        let mut stack = vec![first];
        while let Some(c) = stack.pop() {
            if !tree.insert(c) {
                continue;
            }
            for (nb, _) in self.heavy(c) {
                if nb != from && self.is_sp3_carbon(nb) && !tree.contains(&nb) {
                    stack.push(nb);
                }
            }
        }
        // Arms: paths from a neighbour of `first` into the tree.
        fn arms(
            g: &General<'_, '_>,
            tree: &HashSet<AtomIdx>,
            start: AtomIdx,
            prev: AtomIdx,
        ) -> Vec<Vec<AtomIdx>> {
            let mut out = vec![vec![start]];
            for (nb, _) in g.heavy(start) {
                if nb != prev && tree.contains(&nb) {
                    for mut a in arms(g, tree, nb, start) {
                        a.insert(0, start);
                        out.push(a);
                    }
                }
            }
            out
        }
        let by_nb: Vec<Vec<Vec<AtomIdx>>> = self
            .heavy(first)
            .into_iter()
            .filter(|(nb, _)| *nb != from && tree.contains(nb))
            .map(|(nb, _)| arms(self, &tree, nb, first))
            .collect();
        let mut candidates: Vec<Vec<AtomIdx>> = vec![vec![first]];
        let mut push_both = |p: Vec<AtomIdx>| {
            let mut r = p.clone();
            r.reverse();
            candidates.push(p);
            candidates.push(r);
        };
        for (i, arms_i) in by_nb.iter().enumerate() {
            for a in arms_i {
                let mut p = vec![first];
                p.extend(a);
                push_both(p);
                for arms_j in by_nb.iter().skip(i + 1) {
                    for b in arms_j {
                        let mut q: Vec<AtomIdx> = a.iter().rev().copied().collect();
                        q.push(first);
                        q.extend(b);
                        push_both(q);
                    }
                }
            }
        }
        candidates
    }

    /// Saturated (substituted) alkyl group starting at `first`. The chain
    /// is the longest one through `first`; the free valence gets the
    /// lowest locant, then the substituents (P-29.2, P-31.1.4).
    fn alkyl(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let mut best: Option<(AlkylKey, Vec<AtomIdx>)> = None;
        for p in self.alkyl_candidates(from, first) {
            let attach = p.iter().position(|&c| c == first).ok_or(NS)? + 1;
            let mut s_locs: Vec<usize> = Vec::new();
            for (i, &c) in p.iter().enumerate() {
                for (nb, _) in self.heavy(c) {
                    if !p.contains(&nb) && !(c == first && nb == from) {
                        s_locs.push(i + 1);
                    }
                }
            }
            let key = (
                std::cmp::Reverse(p.len()),
                attach,
                std::cmp::Reverse(s_locs.len()),
                s_locs,
            );
            if best.as_ref().is_none_or(|(b, _)| key < *b) {
                best = Some((key, p));
            }
        }
        let (key, chain) = best.ok_or(NS)?;
        let attach = key.1;
        for &c in &chain {
            self.mark(c);
        }
        let mut subs: Vec<(String, Sub)> = Vec::new();
        for (i, &c) in chain.iter().enumerate() {
            for (nb, o) in self.heavy(c) {
                if chain.contains(&nb) || (c == first && nb == from) {
                    continue;
                }
                if o != BondOrder::Single {
                    return Err(NS);
                }
                subs.push(((i + 1).to_string(), self.sub(c, nb)?));
            }
        }
        Self::alkyl_name(chain.len(), attach, subs)
    }

    /// Spell an alkyl prefix from its chain length, attachment locant and
    /// prefixes.
    fn alkyl_name(n: usize, attach: usize, mut subs: Vec<(String, Sub)>) -> R<Sub> {
        let stem = alkane_stem(n);
        let base = if attach == 1 {
            format!("{stem}yl")
        } else {
            format!("{stem}an-{attach}-yl")
        };
        if subs.is_empty() {
            return Ok(Sub {
                simple: attach == 1,
                name: base,
            });
        }
        // Retained preferred prefix (P-29.6.1): unsubstituted tert-butyl.
        if base == "propan-2-yl" && subs == [("2".to_string(), Sub::simple("methyl"))] {
            return Ok(Sub::simple("tert-butyl"));
        }
        if n == 1 {
            let kinds: HashSet<&str> = subs.iter().map(|(_, s)| s.name.as_str()).collect();
            if kinds.len() > 1 {
                return Err(NS);
            }
            for (loc, _) in subs.iter_mut() {
                loc.clear();
            }
        }
        Ok(Sub {
            name: join_name(&format_prefixes(&subs)?, &base),
            simple: false,
        })
    }
}

/// Alkyl chain key: longest, lowest free-valence locant, most prefixes,
/// lowest prefix locants.
type AlkylKey = (
    std::cmp::Reverse<usize>,
    usize,
    std::cmp::Reverse<usize>,
    Vec<usize>,
);

type ChainKey = (
    std::cmp::Reverse<usize>,
    std::cmp::Reverse<usize>,
    Vec<usize>,
    std::cmp::Reverse<usize>,
    Vec<usize>,
);

/// Ring numbering key: principal locants, all locants, first-cited locants.
type RingKey = (Vec<usize>, Vec<usize>, Vec<usize>);
/// Phenyl numbering key: all locants, first-cited locants.
type ArylKey = (Vec<usize>, Vec<usize>);
/// Tie-break between parent chains: prefix locants in citation order, then the name.
type NameKey = (Vec<usize>, String);
