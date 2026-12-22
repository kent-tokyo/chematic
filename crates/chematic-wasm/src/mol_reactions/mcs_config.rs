//! JSON configuration of the MCS bindings.

use serde::Deserialize;

#[derive(Debug, Clone, Copy, Deserialize)]
pub(super) enum AtomCompareJson {
    #[serde(rename = "elements")]
    Elements,
    #[serde(rename = "any_heavy_atom")]
    AnyHeavyAtom,
    #[serde(rename = "rdkit_any_heavy_atom")]
    RdkitAnyHeavyAtom,
    #[serde(rename = "any")]
    Any,
    #[serde(rename = "isotopes")]
    Isotopes,
}

impl From<AtomCompareJson> for chematic_smarts::McsAtomComparison {
    fn from(v: AtomCompareJson) -> Self {
        use chematic_smarts::McsAtomComparison as A;
        match v {
            AtomCompareJson::Elements => A::Elements,
            AtomCompareJson::AnyHeavyAtom => A::AnyHeavyAtom,
            AtomCompareJson::RdkitAnyHeavyAtom => A::RdkitAnyHeavyAtom,
            AtomCompareJson::Any => A::Any,
            AtomCompareJson::Isotopes => A::Isotopes,
        }
    }
}

#[derive(Debug, Clone, Copy, Deserialize)]
pub(super) enum BondCompareJson {
    #[serde(rename = "order_or_aromatic")]
    OrderOrAromatic,
    #[serde(rename = "order")]
    Order,
    #[serde(rename = "any")]
    Any,
}

impl From<BondCompareJson> for chematic_smarts::McsBondComparison {
    fn from(v: BondCompareJson) -> Self {
        use chematic_smarts::McsBondComparison as B;
        match v {
            BondCompareJson::OrderOrAromatic => B::OrderExact,
            BondCompareJson::Order => B::Order,
            BondCompareJson::Any => B::Any,
        }
    }
}

#[derive(Debug, Clone, Copy, Default, Deserialize)]
pub(super) enum RingCompareJson {
    #[default]
    #[serde(rename = "ignore")]
    Ignore,
    #[serde(rename = "permissive")]
    Permissive,
    #[serde(rename = "strict")]
    Strict,
}

impl From<RingCompareJson> for chematic_smarts::McsRingCompare {
    fn from(v: RingCompareJson) -> Self {
        use chematic_smarts::McsRingCompare as R;
        match v {
            RingCompareJson::Ignore => R::IgnoreRingFusion,
            RingCompareJson::Permissive => R::PermissiveRingFusion,
            RingCompareJson::Strict => R::StrictRingFusion,
        }
    }
}

fn default_threshold() -> f64 {
    1.0
}

fn default_true() -> bool {
    true
}
fn default_min_atoms() -> usize {
    1
}
fn default_atom_compare() -> AtomCompareJson {
    AtomCompareJson::Elements
}
fn default_bond_compare() -> BondCompareJson {
    BondCompareJson::Order
}

/// JSON config for [`mcs_smiles_json_with_config`] -- every field optional.
/// `bondCompare` defaults to `"order"` and `bondCountFirst` to `true` (RDKit
/// `FindMCS` defaults, as in Python); the rest default to `McsConfig::default()`.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
pub(super) struct McsConfigJson {
    #[serde(default = "default_true")]
    pub(super) match_bonds: bool,
    #[serde(default = "default_min_atoms")]
    pub(super) min_atoms: usize,
    #[serde(default)]
    pub(super) timeout_ms: Option<u64>,
    #[serde(default)]
    pub(super) max_search_nodes: Option<usize>,
    #[serde(default)]
    pub(super) ring_matches_ring_only: bool,
    #[serde(default)]
    pub(super) complete_rings_only: bool,
    #[serde(default = "default_atom_compare")]
    pub(super) atom_compare: AtomCompareJson,
    #[serde(default = "default_bond_compare")]
    pub(super) bond_compare: BondCompareJson,
    #[serde(default)]
    pub(super) match_chiral_tag: bool,
    #[serde(default)]
    pub(super) match_charge: bool,
    #[serde(default)]
    pub(super) match_isotope: bool,
    #[serde(default = "default_true")]
    pub(super) maximize_bonds: bool,
    #[serde(default = "default_true")]
    pub(super) bond_count_first: bool,
    #[serde(default)]
    pub(super) rdkit_view: bool,
    #[serde(default = "default_threshold")]
    pub(super) threshold: f64,
    #[serde(default)]
    pub(super) match_valences: bool,
    #[serde(default)]
    pub(super) ring_compare: RingCompareJson,
    #[serde(default)]
    pub(super) seed_smarts: Option<String>,
}

impl McsConfigJson {
    pub(super) fn objective(&self) -> chematic_smarts::McsObjective {
        if self.bond_count_first {
            chematic_smarts::McsObjective::BondCount
        } else {
            chematic_smarts::McsObjective::AtomCount
        }
    }

    /// Run the configured search; the comparison modes override the
    /// `McsConfig` comparator fields.
    pub(super) fn search(
        self,
        mols: &[&chematic_core::Molecule],
    ) -> Result<chematic_smarts::McsOutcome, chematic_smarts::McsOptionsError> {
        let objective = self.objective();
        let (atom, bond) = (self.atom_compare.into(), self.bond_compare.into());
        let mut options = chematic_smarts::McsRdkitOptions::new()
            .with_rdkit_view(self.rdkit_view)
            .with_threshold(self.threshold)
            .with_match_valences(self.match_valences)
            .with_ring_compare(self.ring_compare.into());
        if let Some(seed) = &self.seed_smarts {
            options = options.with_seed_smarts(seed.clone());
        }
        let config = self.into_mcs_config();
        chematic_smarts::find_mcs_with_options_checked(
            mols, &config, objective, atom, bond, &options,
        )
    }

    pub(super) fn into_mcs_config(self) -> chematic_smarts::McsConfig {
        let mut config = chematic_smarts::McsConfig {
            match_bonds: self.match_bonds,
            min_atoms: self.min_atoms,
            timeout_ms: self.timeout_ms,
            ring_matches_ring_only: self.ring_matches_ring_only,
            complete_rings_only: self.complete_rings_only,
            match_chiral_tag: self.match_chiral_tag,
            match_charge: self.match_charge,
            match_isotope: self.match_isotope,
            maximize_bonds: self.maximize_bonds,
            ..chematic_smarts::McsConfig::default()
        };
        // A caller-set timeout is the search bound, as in RDKit `FindMCS`;
        // only an explicit `maxSearchNodes` adds a node cap to it.
        config.max_search_nodes = match (self.max_search_nodes, self.timeout_ms) {
            (Some(limit), _) => Some(limit),
            (None, Some(_)) => None,
            (None, None) => config.max_search_nodes,
        };
        config
    }
}
