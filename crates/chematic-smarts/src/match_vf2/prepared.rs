//! Reusable query-dependent state for SMARTS existence matching.

use super::*;

/// A reusable existence-search plan for an immutable SMARTS query.
pub struct PreparedQuery {
    pub(super) query: std::sync::Arc<QueryMolecule>,
    pub(super) plan: std::sync::Arc<PlanInfo>,
    aromaticity_insensitive: bool,
    required_elements: u128,
    atom_signature: [u64; 24],
    element_requirements: Option<([u16; 128], usize)>,
}

impl PreparedQuery {
    /// Compile the query-dependent search state once.
    pub fn new(query: std::sync::Arc<QueryMolecule>) -> Self {
        let plan = std::sync::Arc::new(PlanInfo::build(&query, None));
        let aromaticity_insensitive = crate::perceived::is_aromaticity_insensitive(&query);
        let required_elements = required_element_mask(&query);
        let element_requirements = prefilter::element_requirements(&plan.implied);
        let atom_signature = prefilter::query_atom_signature(&query);
        Self {
            query,
            plan,
            aromaticity_insensitive,
            required_elements,
            atom_signature,
            element_requirements,
        }
    }

    /// Match using the same perceived-target semantics as `has_match_perceived`.
    pub fn has_match_perceived(&self, mol: &Molecule, config: &MatchConfig) -> bool {
        let query = &self.query;
        if query.atoms.is_empty() || query.atoms.len() > mol.atom_count() {
            return false;
        }
        if config.max_visit_budget.is_none() && self.required_elements != 0 {
            let present = mol.derived(
                chematic_core::derived_cache::DerivedSlot::SmartsElementPresence,
                || element_presence(mol),
            );
            if *present & self.required_elements != self.required_elements {
                return false;
            }
        }
        if config.max_visit_budget.is_none()
            && !prefilter::elements_allow(&self.element_requirements, mol)
        {
            return false;
        }
        let run = |target: &Molecule| {
            let mut props = None;
            if config.max_visit_budget.is_none() && self.atom_signature != [0; 24] {
                let features = target.derived(
                    chematic_core::derived_cache::DerivedSlot::SmartsAtomSignature,
                    || prefilter::target_atom_signature(target),
                );
                if self
                    .atom_signature
                    .iter()
                    .zip(features.signature.iter())
                    .any(|(need, have)| need & !have != 0)
                {
                    return false;
                }
                props = Some(features.atom_props.clone());
            }
            has_match_with_plan(query, target, config, Some(self.plan.clone()), true, props)
        };
        if query.atoms.len() == 1
            && query.bonds.is_empty()
            && matches!(
                query.atoms[0].query,
                AtomQuery::Primitive(AtomPrimitive::AtomicNum(_))
            )
        {
            return run(mol);
        }
        if self.aromaticity_insensitive
            && !chematic_perception::rdkit_sanitize_cleanup_may_apply(mol)
        {
            return run(mol);
        }
        crate::perceived::with_perceived_target(mol, run)
    }
}
