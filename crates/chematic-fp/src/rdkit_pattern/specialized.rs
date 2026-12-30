//! Existence-free enumeration for the fixed PatternFingerprint queries.
use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_smarts::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

#[derive(Clone, Copy)]
enum BondCondition {
    Any,
    SingleOrAromatic,
    Ring,
}

pub(super) struct Plan {
    order: Vec<usize>,
    anchor: Vec<Option<usize>>,
    ring_atom: Vec<bool>,
    edges: Vec<Vec<(usize, BondCondition)>>,
}

impl Plan {
    pub(super) fn compile(query: &QueryMolecule) -> Option<Self> {
        let ring_atom = query
            .atoms
            .iter()
            .map(|a| match a.query {
                AtomQuery::Primitive(AtomPrimitive::Wildcard) => Some(false),
                AtomQuery::Primitive(AtomPrimitive::RingMembership(true)) => Some(true),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()?;
        let mut edges = vec![Vec::new(); query.atoms.len()];
        for bond in &query.bonds {
            let condition = match bond.query {
                BondQuery::Primitive(BondPrimitive::Any) => BondCondition::Any,
                BondQuery::Primitive(BondPrimitive::Ring) => BondCondition::Ring,
                BondQuery::Any => BondCondition::SingleOrAromatic,
                _ => return None,
            };
            edges[bond.atom1].push((bond.atom2, condition));
            edges[bond.atom2].push((bond.atom1, condition));
        }
        let mut order = Vec::new();
        let mut anchor = Vec::new();
        let mut mapped = vec![false; query.atoms.len()];
        while order.len() < query.atoms.len() {
            let q = (0..query.atoms.len())
                .filter(|&i| !mapped[i])
                .max_by_key(|&i| {
                    (
                        edges[i].iter().filter(|(n, _)| mapped[*n]).count(),
                        edges[i].len(),
                        usize::MAX - i,
                    )
                })?;
            anchor.push(edges[q].iter().find(|(n, _)| mapped[*n]).map(|(n, _)| *n));
            order.push(q);
            mapped[q] = true;
        }
        Some(Self {
            order,
            anchor,
            ring_atom,
            edges,
        })
    }
}

pub(super) struct Target<'a> {
    mol: &'a Molecule,
    ring_atoms: Vec<bool>,
    ring_bonds: Vec<bool>,
}

impl<'a> Target<'a> {
    pub(super) fn new(mol: &'a Molecule) -> Self {
        let ring_atoms = chematic_perception::ring_atom_flags(mol);
        let mut ring_bonds = vec![false; mol.bond_count()];
        if ring_atoms.iter().any(|&r| r) {
            let rings = chematic_perception::find_sssr_shared(mol);
            for (idx, bond) in mol.bonds() {
                ring_bonds[idx.0 as usize] = bond.order != BondOrder::Dative
                    && rings
                        .rings()
                        .iter()
                        .any(|ring| ring.contains(&bond.atom1) && ring.contains(&bond.atom2));
            }
        }
        Self {
            mol,
            ring_atoms,
            ring_bonds,
        }
    }

    pub(super) fn for_each(&self, plan: &Plan, mut visit: impl FnMut(&[u32])) {
        if plan.order.len() > self.mol.atom_count() {
            return;
        }
        let mut mapping = vec![u32::MAX; plan.order.len()];
        let mut used = vec![false; self.mol.atom_count()];
        self.search(plan, 0, &mut mapping, &mut used, &mut visit);
    }

    fn search(
        &self,
        plan: &Plan,
        depth: usize,
        mapping: &mut [u32],
        used: &mut [bool],
        visit: &mut impl FnMut(&[u32]),
    ) {
        if depth == plan.order.len() {
            visit(mapping);
            return;
        }
        let q = plan.order[depth];
        let try_atom = |target: AtomIdx, mapping: &mut [u32], used: &mut [bool], visit: &mut _| {
            let t = target.0 as usize;
            if used[t]
                || (plan.ring_atom[q] && !self.ring_atoms[t])
                || self.mol.degree(target) < plan.edges[q].len()
            {
                return;
            }
            for &(neighbor, condition) in &plan.edges[q] {
                if mapping[neighbor] == u32::MAX {
                    continue;
                }
                // Candidates for the anchor are already its neighbors.
                if plan.anchor[depth] == Some(neighbor) && matches!(condition, BondCondition::Any) {
                    continue;
                }
                let Some((bond_idx, bond)) =
                    self.mol.bond_between(target, AtomIdx(mapping[neighbor]))
                else {
                    return;
                };
                let matches = match condition {
                    BondCondition::Any => true,
                    BondCondition::Ring => self.ring_bonds[bond_idx.0 as usize],
                    BondCondition::SingleOrAromatic => matches!(
                        bond.order,
                        BondOrder::Single
                            | BondOrder::Up
                            | BondOrder::Down
                            | BondOrder::Aromatic
                            | BondOrder::QuerySingleOrAromatic
                    ),
                };
                if !matches {
                    return;
                }
            }
            mapping[q] = target.0;
            used[t] = true;
            self.search(plan, depth + 1, mapping, used, visit);
            used[t] = false;
            mapping[q] = u32::MAX;
        };
        if let Some(anchor) = plan.anchor[depth] {
            for (target, _) in self.mol.neighbors(AtomIdx(mapping[anchor])) {
                try_atom(target, mapping, used, visit);
            }
        } else {
            for (target, _) in self.mol.atoms() {
                try_atom(target, mapping, used, visit);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rdkit_pattern::COMPILED_PATTERNS;
    use chematic_smarts::MatchConfig;

    #[test]
    fn specialized_embeddings_match_general_matcher() {
        for smiles in [
            "CCO",
            "c1ccccc1",
            "C1CC1",
            "C12C3C4C1C5C2C3C45",
            "C1=CC2=C(C=C1)C=CC=C2",
            "[Na+].[O-]C=O",
            "C1CCC2(CC1)CCCCC2",
            "C12CCCCC1CCCCC2",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let target = Target::new(&mol);
            for entry in COMPILED_PATTERNS.iter() {
                let super::super::CompiledPattern {
                    query,
                    prepared,
                    plan,
                } = entry;
                let Some(plan) = plan else { continue };
                let mut expected = Vec::new();
                let mut actual = Vec::new();
                let config = MatchConfig {
                    uniquify: false,
                    ..MatchConfig::ignoring_stereo()
                };
                prepared.for_each_embedding(&mol, &config, |m| expected.push(m.to_vec()));
                target.for_each(plan, |m| actual.push(m.to_vec()));
                expected.sort_unstable();
                actual.sort_unstable();
                assert_eq!(actual, expected, "{smiles} {query:?}");
            }
        }
    }
    #[test]
    fn specialized_embeddings_match_for_unusual_bonds() {
        use chematic_core::BondIdx;
        for order in [
            BondOrder::Zero,
            BondOrder::Dative,
            BondOrder::QueryAny,
            BondOrder::QuerySingleOrDouble,
            BondOrder::QuerySingleOrAromatic,
            BondOrder::QueryDoubleOrAromatic,
            BondOrder::Up,
            BondOrder::Down,
        ] {
            let mut mol = chematic_smiles::parse("C1CCC1C").unwrap();
            mol.set_bond_order(BondIdx(0), order);
            let target = Target::new(&mol);
            for entry in COMPILED_PATTERNS.iter() {
                let super::super::CompiledPattern { prepared, plan, .. } = entry;
                let Some(plan) = plan else { continue };
                let mut expected = Vec::new();
                let mut actual = Vec::new();
                prepared.for_each_embedding(&mol, &MatchConfig::ignoring_stereo(), |m| {
                    expected.push(m.to_vec())
                });
                target.for_each(plan, |m| actual.push(m.to_vec()));
                expected.sort_unstable();
                actual.sort_unstable();
                assert_eq!(actual, expected, "{order:?}");
            }
        }
    }
}
