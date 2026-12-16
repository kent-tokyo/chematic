//! Principal-chain selection for the general namer (P-44.3, P-31.1.4).

use super::{Class, General, Group, NS, R};
use chematic_core::{AtomIdx, BondOrder};
use std::collections::HashSet;

/// Parent-chain selection key (smaller is better).
type ChainKey = (
    std::cmp::Reverse<usize>,
    std::cmp::Reverse<usize>,
    Vec<usize>,
    std::cmp::Reverse<usize>,
    Vec<usize>,
);

/// Tie-break between parent chains: prefix locants in citation order, then the name.
type NameKey = (Vec<usize>, String);

impl General<'_, '_> {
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

    pub(super) fn chain_parent(&self, principal: &[Group], top: Option<Class>) -> R<String> {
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
}
