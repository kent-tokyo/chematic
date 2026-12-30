//! RDKit FMCS options that [`McsConfig`] lacks: `Threshold`, `MatchValences`,
//! `RingCompare` (ring-fusion checks) and `InitialSeed` (seed SMARTS).
//!
//! Ported from RDKit 2026.09.3 `Code/GraphMol/FMCS` (`FMCS.cpp`
//! `MCSAtomCompareElements`, `RingBondCountVect`, `ringFusionCheck`;
//! `MaximumCommonSubgraph.cpp` `makeInitialSeeds`, `find`,
//! `generateResultSMARTSAndQueryMol`).

use super::*;
use chematic_perception::AromaticityError;

/// RDKit `rdFMCS.RingCompare`: how partially matched fused rings are treated.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum McsRingCompare {
    /// No ring-fusion check (RDKit `IgnoreRingFusion`, the default).
    #[default]
    IgnoreRingFusion,
    /// RDKit `PermissiveRingFusion`: against each other input, the query
    /// input or that input must not have a ring whose only missing bonds
    /// are fusion bonds.
    PermissiveRingFusion,
    /// RDKit `StrictRingFusion`: neither the query input nor any other input
    /// may have such a ring. Result queries carry RDKit's ring constraints,
    /// except a bond ring constraint the inputs disagree on, so that the
    /// query matches every input.
    StrictRingFusion,
}

/// RDKit FMCS options for [`find_mcs_with_options_checked`].
///
/// Build it with [`McsRdkitOptions::new`] and the `with_*` methods.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct McsRdkitOptions {
    /// RDKit `Threshold`: the fraction of inputs that must contain the MCS
    /// (`0.0..=1.0`, default `1.0`). The MCS always occurs in a query input
    /// and in at least `max(1, ceil(n * threshold) - 1)` others.
    pub threshold: f64,
    /// RDKit `MatchValences`: matched atoms must have equal total valence
    /// (bond orders of the Kekulé form plus hydrogens).
    pub match_valences: bool,
    /// RDKit `RingCompare`.
    pub ring_compare: McsRingCompare,
    /// RDKit `InitialSeed`: a SMARTS fragment the MCS must contain, matched
    /// on the query input (the first input with the fewest bonds). Ignored,
    /// as in RDKit, when no match of it is common to every input.
    pub seed_smarts: Option<String>,
    /// Search the RDKit-parity aromatic and cleanup views of the inputs, as
    /// [`find_mcs_with_rdkit_view_checked`].
    pub rdkit_view: bool,
}

impl Default for McsRdkitOptions {
    fn default() -> Self {
        Self {
            threshold: 1.0,
            match_valences: false,
            ring_compare: McsRingCompare::IgnoreRingFusion,
            seed_smarts: None,
            rdkit_view: false,
        }
    }
}

impl McsRdkitOptions {
    /// Defaults: every input must contain the MCS and no extra checks.
    pub fn new() -> Self {
        Self::default()
    }

    /// Set [`Self::threshold`].
    pub fn with_threshold(mut self, threshold: f64) -> Self {
        self.threshold = threshold;
        self
    }

    /// Set [`Self::match_valences`].
    pub fn with_match_valences(mut self, match_valences: bool) -> Self {
        self.match_valences = match_valences;
        self
    }

    /// Set [`Self::ring_compare`].
    pub fn with_ring_compare(mut self, ring_compare: McsRingCompare) -> Self {
        self.ring_compare = ring_compare;
        self
    }

    /// Set [`Self::seed_smarts`].
    pub fn with_seed_smarts(mut self, seed_smarts: impl Into<String>) -> Self {
        self.seed_smarts = Some(seed_smarts.into());
        self
    }

    /// Set [`Self::rdkit_view`].
    pub fn with_rdkit_view(mut self, rdkit_view: bool) -> Self {
        self.rdkit_view = rdkit_view;
        self
    }
}

/// Invalid [`McsRdkitOptions`] or a failed input view.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum McsOptionsError {
    /// `threshold` is not a finite number in `0.0..=1.0`.
    InvalidThreshold(f64),
    /// `seed_smarts` does not parse.
    InvalidSeedSmarts(String),
    /// An option that cannot be combined with `threshold < 1` (names it).
    UnsupportedWithThreshold(&'static str),
    /// Building an RDKit-parity view failed (`rdkit_view`).
    Aromaticity(AromaticityError),
}

impl std::fmt::Display for McsOptionsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidThreshold(value) => {
                write!(f, "MCS threshold must be between 0 and 1, got {value}")
            }
            Self::InvalidSeedSmarts(message) => write!(f, "invalid MCS seed SMARTS: {message}"),
            Self::UnsupportedWithThreshold(option) => {
                write!(f, "MCS option {option} is not supported with threshold < 1")
            }
            Self::Aromaticity(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for McsOptionsError {}

/// Maximum common substructure with RDKit FMCS options beyond [`McsConfig`];
/// `atom` and `bond` as in [`find_mcs_with_comparison_checked`].
///
/// With `threshold < 1` the search accepts `match_bonds`, comparison modes,
/// charge/isotope/valence matching and `ring_matches_ring_only`; it rejects
/// chirality, complete rings, ring fusion and seeds.
pub fn find_mcs_with_options_checked(
    mols: &[&Molecule],
    config: &McsConfig,
    objective: McsObjective,
    atom: McsAtomComparison,
    bond: McsBondComparison,
    options: &McsRdkitOptions,
) -> Result<McsOutcome, McsOptionsError> {
    if !options.threshold.is_finite() || !(0.0..=1.0).contains(&options.threshold) {
        return Err(McsOptionsError::InvalidThreshold(options.threshold));
    }
    let seed = match &options.seed_smarts {
        Some(smarts) => Some(
            crate::parse_smarts(smarts)
                .map_err(|error| McsOptionsError::InvalidSeedSmarts(error.to_string()))?,
        ),
        None => None,
    };
    let needed = threshold::threshold_targets(mols.len(), options.threshold);
    if mols.len() > 2 && needed + 1 < mols.len() {
        let unsupported = [
            (config.match_chiral_tag, "match_chiral_tag"),
            (config.complete_rings_only, "complete_rings_only"),
            (
                options.ring_compare != McsRingCompare::IgnoreRingFusion,
                "ring_compare",
            ),
            (seed.is_some(), "seed_smarts"),
        ];
        if let Some((_, name)) = unsupported.iter().find(|(set, _)| *set) {
            return Err(McsOptionsError::UnsupportedWithThreshold(name));
        }
    }
    if mols.iter().any(|mol| {
        mol.atom_count() > config.max_atoms_per_molecule
            || mol.bond_count() > config.max_bonds_per_molecule
    }) {
        return Ok(McsOutcome::ResourceLimited(QueryMolecule::new()));
    }
    if options.rdkit_view {
        let views: Vec<_> = mols
            .iter()
            .map(|mol| chematic_perception::apply_aromaticity_rdkit_parity_shared(mol))
            .collect();
        let prepared = views
            .iter()
            .map(|view| view.as_ref().as_ref().map_err(Clone::clone))
            .collect::<Result<Vec<_>, _>>()
            .map_err(McsOptionsError::Aromaticity)?;
        return Ok(search_with_options(
            &prepared, config, objective, atom, bond, options, seed, needed,
        ));
    }
    let perceived: Vec<_> = mols
        .iter()
        .map(|mol| chematic_perception::with_perceived_aromaticity(mol))
        .collect();
    let mols: Vec<&Molecule> = perceived.iter().map(AsRef::as_ref).collect();
    Ok(search_with_options(
        &mols, config, objective, atom, bond, options, seed, needed,
    ))
}

#[allow(clippy::too_many_arguments)]
fn search_with_options(
    mols: &[&Molecule],
    config: &McsConfig,
    objective: McsObjective,
    atom: McsAtomComparison,
    bond: McsBondComparison,
    options: &McsRdkitOptions,
    seed: Option<QueryMolecule>,
    needed: usize,
) -> McsOutcome {
    if mols.len() >= 2 && needed + 1 >= mols.len() {
        let query_input = (0..mols.len())
            .min_by_key(|&index| mols[index].bond_count())
            .expect("two or more inputs");
        if query_input != 0 {
            // Grow on RDKit's query input (fewest bonds): fewer start atoms,
            // often a much smaller search, and the complete-ring and seed
            // checks can prune there. The optimum does not depend on the
            // input order.
            let reordered: Vec<&Molecule> = std::iter::once(mols[query_input])
                .chain(
                    (0..mols.len())
                        .filter(|&i| i != query_input)
                        .map(|i| mols[i]),
                )
                .collect();
            return search_with_options(
                &reordered, config, objective, atom, bond, options, seed, needed,
            );
        }
    }
    let rdkit_heavy = atom == McsAtomComparison::RdkitAnyHeavyAtom;
    let atom = if rdkit_heavy {
        McsAtomComparison::AnyHeavyAtom
    } else {
        atom
    };
    let mut search = SearchConfig::with(config, atom, bond);
    if mols.len() < 2 {
        return find_mcs_impl(mols, &search, rdkit_heavy, objective);
    }
    let valences = options
        .match_valences
        .then(|| mols.iter().map(|mol| total_valences(mol)).collect());
    // Three or more inputs that must all contain the MCS: grow connected
    // bond subgraphs of the query input and test containment in each target
    // (RDKit's approach, `threshold::find_threshold_mcs` with every target
    // needed) instead of mapping all inputs at once, whose branching grows
    // with every input and often hit the default node limit. Options that
    // module does not support keep the simultaneous search.
    let query_subgraphs = mols.len() > 2
        && !config.match_chiral_tag
        && !config.complete_rings_only
        && options.ring_compare == McsRingCompare::IgnoreRingFusion
        && seed.is_none();
    if needed + 1 < mols.len() || query_subgraphs {
        return threshold::find_threshold_mcs(
            mols,
            &search,
            rdkit_heavy,
            objective,
            valences,
            needed,
        );
    }
    let query_input = (0..mols.len())
        .min_by_key(|&index| mols[index].bond_count())
        .expect("two or more inputs");
    let fusion = (options.ring_compare != McsRingCompare::IgnoreRingFusion)
        .then(|| RingFusion::new(mols, options.ring_compare, query_input));
    let seeds = seed.map(|seed| seed_embeddings(&seed, mols[query_input], query_input));
    let with_seed = seeds.is_some();
    search.extras = Some(Box::new(Extras {
        valences,
        fusion,
        seeds,
    }));
    let outcome = find_mcs_impl(mols, &search, rdkit_heavy, objective);
    if with_seed && outcome_is_empty(&outcome) {
        // RDKit ignores a seed that is not common to every input.
        if let Some(extras) = search.extras.as_mut() {
            extras.seeds = None;
        }
        return find_mcs_impl(mols, &search, rdkit_heavy, objective);
    }
    if options.ring_compare != McsRingCompare::IgnoreRingFusion
        && let McsOutcome::Exhaustive(query) = &outcome
        && query.bonds.is_empty()
        && let Some(fallback) = first_common_bond(mols, &search, rdkit_heavy, query_input)
    {
        return McsOutcome::Exhaustive(fallback);
    }
    outcome
}

/// RDKit's fallback when no bond-containing MCS passes the ring-fusion
/// check: `find` returns the first initial seed, the lowest-index bond of the
/// query input common to every input, built while the final match check is
/// switched off (`MaximumCommonSubgraph::find`, `getMaxNumberBonds() == 0`).
/// Under `complete_rings_only` a ring bond is not taken.
fn first_common_bond(
    mols: &[&Molecule],
    search: &SearchConfig,
    rdkit_heavy: bool,
    query_input: usize,
) -> Option<QueryMolecule> {
    if search.min_atoms > 2 {
        return None;
    }
    let ring_sets: Vec<RingSet> = mols.iter().map(|mol| find_sssr(mol)).collect();
    let valences = search
        .extras
        .as_ref()
        .and_then(|extras| extras.valences.as_ref());
    let query = mols[query_input];
    let atom_ok = |qa: AtomIdx, mi: usize, ta: AtomIdx| {
        atoms_compatible(
            query.atom(qa),
            mols[mi].atom(ta),
            &search.atom,
            rdkit_heavy,
            search.match_chiral_tag,
            search.match_charge,
            search.match_isotope,
        ) && valences.is_none_or(|v| v[query_input][qa.0 as usize] == v[mi][ta.0 as usize])
            && (!search.ring_matches_ring_only
                || ring_sets[query_input].contains_atom(qa) == ring_sets[mi].contains_atom(ta))
    };
    for (_, bond) in query.bonds() {
        let (qa, qb) = (bond.atom1, bond.atom2);
        let q_ring = bond_in_ring(query, &ring_sets[query_input], qa, qb);
        if search.complete_rings_only && q_ring {
            continue;
        }
        let rows: Option<Vec<(AtomIdx, AtomIdx)>> = (0..mols.len())
            .map(|mi| {
                if mi == query_input {
                    return Some((qa, qb));
                }
                mols[mi].bonds().find_map(|(_, other)| {
                    [(other.atom1, other.atom2), (other.atom2, other.atom1)]
                        .into_iter()
                        .find(|&(x, y)| {
                            atom_ok(qa, mi, x)
                                && atom_ok(qb, mi, y)
                                && (!search.match_bonds
                                    || bonds_compatible(bond.order, other.order, &search.bond))
                                && (!search.bond_ring_matches_ring_only()
                                    || q_ring == bond_in_ring(mols[mi], &ring_sets[mi], x, y))
                        })
                })
            })
            .collect();
        if let Some(rows) = rows {
            let rows = vec![
                rows.iter().map(|&(a, _)| a).collect(),
                rows.iter().map(|&(_, b)| b).collect(),
            ];
            let mapping = threshold::mapping_from_rows(mols, rows, 1, Vec::new());
            let mut result = build_query(mols, &mapping, search, &ring_sets);
            if let Some(extras) = &search.extras {
                extras.decorate(&mut result, mols, &mapping, search);
            }
            return Some(result);
        }
    }
    None
}

fn outcome_is_empty(outcome: &McsOutcome) -> bool {
    match outcome {
        McsOutcome::Exhaustive(query) => query.atoms.is_empty(),
        _ => false,
    }
}

/// RDKit `Atom::getTotalValence`: Kekulé bond orders plus hydrogens.
pub(super) fn total_valences(mol: &Molecule) -> Vec<u8> {
    let kekule = chematic_core::kekulize(mol).ok();
    mol.atoms()
        .map(|(idx, _)| {
            let mut valence = u32::from(chematic_core::valence::implicit_hcount(mol, idx));
            let mut aromatic = 0u32;
            for (_, bond) in mol.neighbors(idx) {
                let order = kekule
                    .as_ref()
                    .and_then(|orders| orders.get(&bond).copied())
                    .unwrap_or(mol.bond(bond).order);
                match order {
                    BondOrder::Aromatic => aromatic += 1,
                    BondOrder::Zero | BondOrder::Dative => {}
                    other => valence += u32::from(other.order_int()),
                }
            }
            // Unkekulizable input: count aromatic bonds as 1.5, as RDKit's
            // explicit-valence sum does before rounding.
            valence += (aromatic * 3).div_ceil(2);
            valence.min(u32::from(u8::MAX)) as u8
        })
        .collect()
}

/// Per-search data for the options that act inside the main search.
pub(crate) struct Extras {
    valences: Option<Vec<Vec<u8>>>,
    fusion: Option<RingFusion>,
    seeds: Option<SeedEmbeddings>,
}

impl Extras {
    /// The seed SMARTS matches on the query input, as (input, matches).
    pub(super) fn seed_matches(&self) -> Option<(usize, &[SeedMatch])> {
        self.seeds
            .as_ref()
            .map(|seeds| (seeds.query, seeds.embeddings.as_slice()))
    }

    /// Total valence of `atom` in input `mi` under `MatchValences`.
    pub(super) fn valence(&self, mi: usize, atom: AtomIdx) -> Option<u8> {
        self.valences
            .as_ref()
            .map(|valences| valences[mi][atom.0 as usize])
    }

    /// `MatchValences` for atom `a0` of the first input and `ai` of input `mi`.
    pub(super) fn valences_match(&self, a0: AtomIdx, mi: usize, ai: AtomIdx) -> bool {
        self.valences
            .as_ref()
            .is_none_or(|valences| valences[0][a0.0 as usize] == valences[mi][ai.0 as usize])
    }

    /// Whether some growth of `mapping` can still pass the ring-fusion check
    /// (see [`RingFusion::can_still_pass`]).
    pub(super) fn fusion_still_possible(
        &self,
        state: &McsState<'_>,
        mapping: &PartialMapping,
    ) -> bool {
        self.fusion
            .as_ref()
            .is_none_or(|fusion| fusion.can_still_pass(state, mapping))
    }

    /// RDKit's final match checks: ring fusion and the initial seed.
    pub(super) fn accepts(
        &self,
        mols: &[&Molecule],
        mapping: &PartialMapping,
        config: &SearchConfig,
        ring_sets: &[RingSet],
    ) -> bool {
        if self.fusion.is_none() && self.seeds.is_none() {
            return true;
        }
        let pairs = common_bond_pairs(mols, mapping, config, ring_sets);
        if let Some(seeds) = &self.seeds
            && !seeds.contained(mols, mapping, &pairs)
        {
            return false;
        }
        self.fusion
            .as_ref()
            .is_none_or(|fusion| fusion.honored(mols, mapping, &pairs))
    }

    /// RDKit's `StrictRingFusion` result constraints.
    pub(super) fn decorate(
        &self,
        query: &mut QueryMolecule,
        mols: &[&Molecule],
        mapping: &PartialMapping,
        config: &SearchConfig,
    ) {
        if let Some(fusion) = &self.fusion
            && fusion.mode == McsRingCompare::StrictRingFusion
            && !query.atoms.is_empty()
        {
            fusion.decorate_strict(query, mols, mapping, config);
        }
    }
}

/// Query-atom pairs joined by a bond of the common subgraph.
fn common_bond_pairs(
    mols: &[&Molecule],
    mapping: &PartialMapping,
    config: &SearchConfig,
    ring_sets: &[RingSet],
) -> Vec<(usize, usize)> {
    let mut pairs = Vec::new();
    for q1 in 0..mapping.size {
        for q2 in (q1 + 1)..mapping.size {
            if mapped_rows_share_common_bond(mols, mapping, q1, q2, config, ring_sets) {
                pairs.push((q1, q2));
            }
        }
    }
    pairs
}

/// Bonds of input `mi` that the common subgraph covers.
fn covered_bonds(
    mol: &Molecule,
    mapping: &PartialMapping,
    mi: usize,
    pairs: &[(usize, usize)],
) -> Vec<bool> {
    let mut covered = vec![false; mol.bond_count()];
    for &(q1, q2) in pairs {
        let (a, b) = (mapping.query_to_mol[q1][mi], mapping.query_to_mol[q2][mi]);
        if let Some((bond, _)) = mol.bond_between(a, b) {
            covered[bond.0 as usize] = true;
        }
    }
    covered
}

/// RDKit's default ring set (symmetrized SSSR). Perception's symmetrized
/// SSSR misses the third ring of bicyclo[2.2.2] cages, which the SMARTS
/// ring-count model recovers; use its extra rings when perception adds none,
/// as [`crate::rdkit_ring_model::build_shared_symmetrized_ring_model`] does.
pub(super) fn rdkit_rings(mol: &Molecule) -> Vec<Vec<AtomIdx>> {
    let sssr = find_sssr(mol);
    let mut rings = chematic_perception::find_symmetrized_sssr(mol)
        .rings()
        .to_vec();
    if rings.len() == sssr.ring_count()
        && let Ok(model) = crate::rdkit_ring_model::build_rdkit_parity_ring_model(
            mol,
            &sssr,
            &crate::rdkit_ring_model::RdkitRingModelBudget::default(),
        )
    {
        rings.extend(model.extra_rings().iter().cloned());
    }
    rings
}

/// RDKit ring information (symmetrized SSSR) of one input, by bonds.
struct RingBonds {
    /// Bond indices of each ring.
    rings: Vec<Vec<usize>>,
    /// Rings through each bond.
    bond_rings: Vec<Vec<usize>>,
    /// Atoms of each ring.
    ring_atoms: Vec<Vec<AtomIdx>>,
}

impl RingBonds {
    fn new(mol: &Molecule) -> Self {
        let ring_atoms = rdkit_rings(mol);
        let mut bond_rings = vec![Vec::new(); mol.bond_count()];
        let mut rings = Vec::new();
        for (index, ring) in ring_atoms.iter().enumerate() {
            let bonds: Vec<usize> = (0..ring.len())
                .filter_map(|i| {
                    let (bond, _) = mol.bond_between(ring[i], ring[(i + 1) % ring.len()])?;
                    bond_rings[bond.0 as usize].push(index);
                    Some(bond.0 as usize)
                })
                .collect();
            rings.push(bonds);
        }
        Self {
            rings,
            bond_rings,
            ring_atoms,
        }
    }

    /// RDKit `RingBondCountVect::isRingFusionHonored` for the covered bonds.
    fn fusion_honored(&self, covered: &[bool]) -> bool {
        let ring_count = self.rings.len();
        let bond_count = covered.len();
        // Pass 1: MCS ring bonds of each ring, split by fusion.
        let mut non_fused = vec![vec![false; bond_count]; ring_count];
        let mut fused = vec![vec![false; bond_count]; ring_count];
        let mut in_ring = vec![vec![false; bond_count]; ring_count];
        for (bond, rings) in self.bond_rings.iter().enumerate() {
            if !covered[bond] {
                continue;
            }
            for &ring in rings {
                in_ring[ring][bond] = true;
                if rings.len() == 1 {
                    non_fused[ring][bond] = true;
                } else {
                    fused[ring][bond] = true;
                }
            }
        }
        // Pass 2: a fused bond of a ring with no non-fused MCS bond that is
        // not fully covered by fused bonds stops counting for that ring; a
        // fused bond left in exactly one ring counts as non-fused there.
        let non_fused_pass1: Vec<usize> = non_fused.iter().map(|bits| count(bits)).collect();
        let fused_pass1: Vec<usize> = fused.iter().map(|bits| count(bits)).collect();
        for bond in (0..bond_count).filter(|&bond| covered[bond]) {
            let mut last = None;
            let mut kept = 0;
            for ring in 0..ring_count {
                if !fused[ring][bond] {
                    continue;
                }
                if non_fused_pass1[ring] == 0 && fused_pass1[ring] < self.rings[ring].len() {
                    fused[ring][bond] = false;
                } else {
                    kept += 1;
                    last = Some(ring);
                }
            }
            if kept == 1
                && let Some(ring) = last
            {
                non_fused[ring][bond] = true;
                fused[ring][bond] = false;
            }
        }
        (0..ring_count).all(|ring| {
            let bonds = &self.rings[ring];
            let in_mcs = count(&in_ring[ring]);
            if in_mcs == 0 || in_mcs == bonds.len() {
                return true;
            }
            let missing_fused = bonds
                .iter()
                .filter(|&&bond| {
                    self.bond_rings[bond].len() > 1 && !non_fused[ring][bond] && !fused[ring][bond]
                })
                .count();
            missing_fused + count(&fused[ring]) + count(&non_fused[ring]) != bonds.len()
        })
    }
}

fn count(bits: &[bool]) -> usize {
    bits.iter().filter(|&&bit| bit).count()
}

/// RDKit `RingCompare` final check.
struct RingFusion {
    mode: McsRingCompare,
    query: usize,
    rings: Vec<RingBonds>,
}

impl RingFusion {
    fn new(mols: &[&Molecule], mode: McsRingCompare, query: usize) -> Self {
        Self {
            mode,
            query,
            rings: mols.iter().map(|mol| RingBonds::new(mol)).collect(),
        }
    }

    /// RDKit `ringFusionCheck` between the query input and every other input.
    fn honored(
        &self,
        mols: &[&Molecule],
        mapping: &PartialMapping,
        pairs: &[(usize, usize)],
    ) -> bool {
        let honored: Vec<bool> = self
            .rings
            .iter()
            .enumerate()
            .map(|(mi, rings)| rings.fusion_honored(&covered_bonds(mols[mi], mapping, mi, pairs)))
            .collect();
        (0..mols.len()).filter(|&mi| mi != self.query).all(|mi| {
            if self.mode == McsRingCompare::StrictRingFusion {
                honored[self.query] && honored[mi]
            } else {
                honored[self.query] || honored[mi]
            }
        })
    }

    /// Whether no input's ring rules out `fusion_honored` for every growth
    /// of `mapping` (see `permanently_dishonored`). A bond is lost when both
    /// ends are mapped without it, or (first input) the bond or an unmapped
    /// end is excluded, or (other inputs) its mapped end's first-input
    /// partner has no open bond left.
    fn can_still_pass(&self, state: &McsState<'_>, mapping: &PartialMapping) -> bool {
        let mols = state.mols;
        let lost: Vec<bool> = (0..mols.len())
            .map(|mi| self.permanently_dishonored(state, mapping, mi))
            .collect();
        (0..mols.len()).filter(|&mi| mi != self.query).all(|mi| {
            if self.mode == McsRingCompare::StrictRingFusion {
                !lost[self.query] && !lost[mi]
            } else {
                !lost[self.query] || !lost[mi]
            }
        })
    }

    fn permanently_dishonored(
        &self,
        state: &McsState<'_>,
        mapping: &PartialMapping,
        mi: usize,
    ) -> bool {
        let mol = state.mols[mi];
        let rings = &self.rings[mi];
        if rings.rings.is_empty() || mapping.size < 2 {
            return false;
        }
        let mut covered = vec![false; mol.bond_count()];
        for (q1, row) in mapping.query_to_mol.iter().enumerate() {
            for (neighbor, bond) in mol.neighbors(row[mi]) {
                if let Some(q2) = mapping.query_idx_of(mi, neighbor)
                    && q2 > q1
                    && mapped_rows_share_common_bond(
                        state.mols,
                        mapping,
                        q1,
                        q2,
                        state.config,
                        &state.ring_sets,
                    )
                {
                    covered[bond.0 as usize] = true;
                }
            }
        }
        let lost = |bond: usize| {
            let entry = mol.bond(BondIdx(bond as u32));
            let (a, b) = (entry.atom1, entry.atom2);
            let (mapped_a, mapped_b) = (mapping.is_mapped(mi, a), mapping.is_mapped(mi, b));
            if mapped_a && mapped_b {
                return true;
            }
            if mi == 0 {
                return !state.source_bond_allowed(BondIdx(bond as u32))
                    || (!mapped_a && state.atom_bound.is_excluded(a))
                    || (!mapped_b && state.atom_bound.is_excluded(b));
            }
            // Another input: a bond from a mapped atom can only become common
            // through an open bond of its first-input partner.
            let mapped = if mapped_a {
                a
            } else if mapped_b {
                b
            } else {
                return false;
            };
            let row = mapping.query_idx_of(mi, mapped).expect("mapped");
            let partner = mapping.query_to_mol[row][0];
            !state.mols[0]
                .neighbors(partner)
                .any(|(neighbor, source_bond)| {
                    !mapping.is_mapped(0, neighbor)
                        && !state.atom_bound.is_excluded(neighbor)
                        && state.source_bond_allowed(source_bond)
                })
        };
        // `fusion_honored` fails for good on an incomplete ring (one with a
        // lost bond) when every bond of it counts as common or missing fused:
        // all its single-ring bonds are common, or it has none and some bond
        // is common (pass 2 then drops its common bonds from the fused ones).
        rings.rings.iter().any(|bonds| {
            let single: Vec<usize> = bonds
                .iter()
                .copied()
                .filter(|&b| rings.bond_rings[b].len() == 1)
                .collect();
            let failing = if single.is_empty() {
                bonds.iter().any(|&b| covered[b])
            } else {
                single.iter().all(|&b| covered[b])
            };
            failing && bonds.iter().any(|&b| !covered[b] && lost(b))
        })
    }

    /// RDKit `generateResultSMARTSAndQueryMol` under `MatchFusedRingsStrict`:
    /// ring-bond constraints on every bond whose ring state all inputs share,
    /// and `[r<size>,!R1]` on atoms lying
    /// in exactly one ring, when that ring is complete in the MCS.
    fn decorate_strict(
        &self,
        query: &mut QueryMolecule,
        mols: &[&Molecule],
        mapping: &PartialMapping,
        config: &SearchConfig,
    ) {
        let qi = self.query;
        let mol = mols[qi];
        let rings = &self.rings[qi];
        let mut covered = vec![false; mol.bond_count()];
        for bond in &query.bonds {
            let a = mapping.query_to_mol[bond.atom1][qi];
            let b = mapping.query_to_mol[bond.atom2][qi];
            if let Some((index, _)) = mol.bond_between(a, b) {
                covered[index.0 as usize] = true;
            }
        }
        let complete: Vec<bool> = rings
            .rings
            .iter()
            .map(|bonds| bonds.iter().all(|&bond| covered[bond]))
            .collect();
        let atom_ring_only = config.ring_matches_ring_only;
        for (q, row) in mapping.query_to_mol.iter().enumerate() {
            let atom = row[qi];
            let member: Vec<usize> = (0..rings.ring_atoms.len())
                .filter(|&ring| rings.ring_atoms[ring].contains(&atom))
                .collect();
            let complete_count = member.iter().filter(|&&ring| complete[ring]).count();
            if atom_ring_only && complete_count == 0 {
                continue; // `build_query` already constrains ring membership
            }
            if let ([ring], 1) = (member.as_slice(), complete_count) {
                let size = rings.ring_atoms[*ring].len().min(usize::from(u8::MAX)) as u8;
                let constraint = AtomQuery::Or(
                    Box::new(AtomQuery::Primitive(AtomPrimitive::MinRingSize(size))),
                    Box::new(AtomQuery::Not(Box::new(AtomQuery::Primitive(
                        AtomPrimitive::RingCount(1),
                    )))),
                );
                let atom_query = std::mem::replace(
                    &mut query.atoms[q].query,
                    AtomQuery::Primitive(AtomPrimitive::AtomicNum(0)),
                );
                query.atoms[q].query = AtomQuery::And(Box::new(atom_query), Box::new(constraint));
            }
        }
        if !config.bond_ring_matches_ring_only() {
            for bond in &mut query.bonds {
                let in_ring = |mi: usize| {
                    let a = mapping.query_to_mol[bond.atom1][mi];
                    let b = mapping.query_to_mol[bond.atom2][mi];
                    mols[mi].bond_between(a, b).is_some_and(|(index, _)| {
                        !self.rings[mi].bond_rings[index.0 as usize].is_empty()
                    })
                };
                // RDKit takes the ring state from the query input alone, so
                // its SMARTS can miss an input that maps a ring bond to a
                // chain bond; leave such a bond unconstrained instead.
                let in_ring_query = in_ring(qi);
                if (0..mols.len()).any(|mi| in_ring(mi) != in_ring_query) {
                    continue;
                }
                let in_ring = in_ring_query;
                let old =
                    std::mem::replace(&mut bond.query, BondQuery::Primitive(BondPrimitive::Any));
                bond.query = constrain_ring_bond(old, in_ring);
            }
        }
    }
}

/// Query-input atoms of one seed match and the bonds the seed spells out.
pub(super) type SeedMatch = (Vec<AtomIdx>, Vec<(AtomIdx, AtomIdx)>);

/// Matches of the seed SMARTS on the query input.
struct SeedEmbeddings {
    query: usize,
    embeddings: Vec<SeedMatch>,
}

fn seed_embeddings(seed: &QueryMolecule, mol: &Molecule, query: usize) -> SeedEmbeddings {
    let mut embeddings = Vec::new();
    for found in crate::find_matches(seed, mol) {
        let atom_of = |index: usize| found.get(&index).copied();
        let atoms: Option<Vec<AtomIdx>> = (0..seed.atoms.len()).map(atom_of).collect();
        let bonds: Option<Vec<(AtomIdx, AtomIdx)>> = seed
            .bonds
            .iter()
            .map(|bond| Some((atom_of(bond.atom1)?, atom_of(bond.atom2)?)))
            .collect();
        if let (Some(atoms), Some(bonds)) = (atoms, bonds) {
            embeddings.push((atoms, bonds));
        }
    }
    SeedEmbeddings { query, embeddings }
}

impl SeedEmbeddings {
    /// The common subgraph covers every atom and seed bond of some match.
    fn contained(
        &self,
        mols: &[&Molecule],
        mapping: &PartialMapping,
        pairs: &[(usize, usize)],
    ) -> bool {
        let qi = self.query;
        let covered = covered_bonds(mols[qi], mapping, qi, pairs);
        self.embeddings.iter().any(|(atoms, bonds)| {
            atoms.iter().all(|&atom| mapping.is_mapped(qi, atom))
                && bonds.iter().all(|&(a, b)| {
                    mols[qi]
                        .bond_between(a, b)
                        .is_some_and(|(index, _)| covered[index.0 as usize])
                })
        })
    }
}
