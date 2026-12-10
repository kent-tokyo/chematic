//! Local environments: a selected group and the residues around it, in a
//! deposited model or a reconstructed biological assembly.

mod annotate;

use std::collections::{BTreeMap, HashSet};

use super::selection::grid::Grid;
use super::{
    MmcifChainInstance, MmcifDepositedConnection, MmcifMacromolecule, MmcifMoleculeKind,
    MmcifSelection, MmcifStructureError,
};
use crate::MmcifParseLimits;
use crate::mmcif::structure::contacts::{distance_between, validate_cutoff};

/// What to collect around each copy of the query.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct MmcifEnvironmentOptions {
    /// Inclusive neighbor distance (Å).
    pub cutoff_angstrom: f64,
    pub model_num: i32,
    /// Build this biological assembly first; `None` uses the deposited model.
    pub assembly_id: Option<String>,
    pub include_water: bool,
    pub include_metals: bool,
    /// Include every atom of a residue with any atom within the cutoff;
    /// otherwise include only the atoms within the cutoff.
    pub whole_residues: bool,
    /// Limit candidate neighbor rows (source atom rows, any copy).
    pub neighbors: Option<MmcifSelection>,
    /// Expanded atom limit for assemblies.
    pub max_atoms: usize,
}

impl Default for MmcifEnvironmentOptions {
    fn default() -> Self {
        Self {
            cutoff_angstrom: 4.0,
            model_num: 1,
            assembly_id: None,
            include_water: true,
            include_metals: true,
            whole_residues: true,
            neighbors: None,
            max_atoms: MmcifParseLimits::default().max_atoms,
        }
    }
}

impl MmcifEnvironmentOptions {
    pub fn new(cutoff_angstrom: f64) -> Self {
        Self {
            cutoff_angstrom,
            ..Self::default()
        }
    }

    pub fn model(mut self, model_num: i32) -> Self {
        self.model_num = model_num;
        self
    }

    pub fn assembly(mut self, assembly_id: impl Into<String>) -> Self {
        self.assembly_id = Some(assembly_id.into());
        self
    }

    pub fn water(mut self, include: bool) -> Self {
        self.include_water = include;
        self
    }

    pub fn metals(mut self, include: bool) -> Self {
        self.include_metals = include;
        self
    }

    pub fn whole_residues(mut self, whole: bool) -> Self {
        self.whole_residues = whole;
        self
    }

    pub fn neighbors(mut self, selection: MmcifSelection) -> Self {
        self.neighbors = Some(selection);
        self
    }

    pub fn max_atoms(mut self, max_atoms: usize) -> Self {
        self.max_atoms = max_atoms;
        self
    }
}

/// One copy of a deposited label chain used by an environment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifEnvironmentInstance {
    pub label_asym_id: String,
    /// Assembly operation IDs (rightmost applied first); empty for the
    /// deposited model.
    pub operation_ids: Vec<String>,
}

/// One atom of an environment. `atom_index` is the source atom row and
/// `coordinates` are those of this copy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MmcifEnvironmentAtom {
    /// Index into [`MmcifEnvironment::instances`].
    pub instance: usize,
    pub atom_index: usize,
    pub coordinates: [f64; 3],
    pub in_query: bool,
    /// Distance to the nearest query atom (0 for query atoms).
    pub distance_angstrom: f64,
}

/// One residue copy of an environment.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifEnvironmentResidue {
    /// Index into [`MmcifEnvironment::instances`].
    pub instance: usize,
    pub residue_index: usize,
    pub kind: MmcifMoleculeKind,
    pub in_query: bool,
    /// Nearest (query row, residue row, distance); `None` for query residues.
    pub nearest: Option<(usize, usize, f64)>,
    /// Indices into [`MmcifMacromolecule::secondary_structure`].
    pub secondary_structure: Vec<usize>,
}

/// A deposited connection with at least one endpoint inside the environment.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifEnvironmentConnection {
    pub connection: MmcifDepositedConnection,
    /// The copy whose atoms are checked for each endpoint.
    pub operation_ids: Vec<String>,
    /// Per endpoint: whether one of its rows is in the environment under
    /// `operation_ids`. A partner with a nonidentity deposited symmetry
    /// code is never counted as present.
    pub present: Vec<bool>,
}

impl MmcifEnvironmentConnection {
    /// All endpoints are inside the environment.
    pub fn is_complete(&self) -> bool {
        self.present.iter().all(|&present| present)
    }
}

/// A query copy and its surroundings.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifEnvironment {
    pub model_num: i32,
    pub assembly_id: Option<String>,
    /// Operation IDs of the query copy.
    pub operation_ids: Vec<String>,
    pub instances: Vec<MmcifEnvironmentInstance>,
    /// Ordered by instance, then source row.
    pub atoms: Vec<MmcifEnvironmentAtom>,
    /// Ordered by instance, then source residue.
    pub residues: Vec<MmcifEnvironmentResidue>,
    pub connections: Vec<MmcifEnvironmentConnection>,
}

impl MmcifEnvironment {
    /// Source atom rows of the environment (each copy listed once per copy).
    pub fn atom_indices(&self) -> Vec<usize> {
        self.atoms.iter().map(|atom| atom.atom_index).collect()
    }
}

struct Query<'a> {
    operation_ids: &'a [String],
    instances: Vec<usize>,
    rows: Vec<usize>,
    points: Vec<[f64; 3]>,
    residues: HashSet<usize>,
}

impl MmcifMacromolecule {
    /// Extract the surroundings of every copy of `query` in the chosen model
    /// or assembly. Copies are grouped by assembly operation, so each
    /// biotin of a streptavidin tetramer gives its own environment. Query
    /// rows absent from the model are ignored; residues holding a query row
    /// in the same copy are query residues, never neighbors.
    pub fn environments(
        &self,
        query: &MmcifSelection,
        options: &MmcifEnvironmentOptions,
    ) -> Result<Vec<MmcifEnvironment>, MmcifStructureError> {
        validate_cutoff(options.cutoff_angstrom)?;
        self.check_selection(query)?;
        if let Some(neighbors) = &options.neighbors {
            self.check_selection(neighbors)?;
        }
        let set = self.coordinate_set(
            options.model_num,
            options.assembly_id.as_deref(),
            options.max_atoms,
        )?;
        let copies = self.query_copies(set.chains(), query);
        if copies.is_empty() {
            return Err(MmcifStructureError::EmptySelection);
        }
        let connections = self.deposited_connections(options.model_num, None)?;
        Ok(copies
            .into_iter()
            .map(|copy| self.environment(set.chains(), &copy, options, &connections))
            .collect())
    }

    fn query_copies<'a>(
        &self,
        chains: &'a [MmcifChainInstance],
        query: &MmcifSelection,
    ) -> Vec<Query<'a>> {
        let map = &self.structure.document().atom_to_residue;
        let mut copies: Vec<Query<'a>> = Vec::new();
        for (instance, chain) in chains.iter().enumerate() {
            let selected: Vec<_> = chain
                .atoms
                .iter()
                .filter(|atom| query.contains(atom.atom_index))
                .collect();
            if selected.is_empty() {
                continue;
            }
            let position = copies
                .iter()
                .position(|copy| copy.operation_ids == chain.operation_ids.as_slice());
            let copy = match position {
                Some(index) => &mut copies[index],
                None => {
                    copies.push(Query {
                        operation_ids: &chain.operation_ids,
                        instances: Vec::new(),
                        rows: Vec::new(),
                        points: Vec::new(),
                        residues: HashSet::new(),
                    });
                    copies.last_mut().expect("just pushed")
                }
            };
            copy.instances.push(instance);
            for atom in selected {
                copy.rows.push(atom.atom_index);
                copy.points.push(atom.coordinates);
                copy.residues.insert(map[atom.atom_index]);
            }
        }
        copies
    }

    fn neighbor_allowed(&self, residue: usize, options: &MmcifEnvironmentOptions) -> bool {
        let kind = self
            .classify(&self.structure.document().residues[residue])
            .0;
        (options.include_water || kind != MmcifMoleculeKind::Water)
            && (options.include_metals || kind != MmcifMoleculeKind::MetalIon)
    }

    fn environment(
        &self,
        chains: &[MmcifChainInstance],
        query: &Query<'_>,
        options: &MmcifEnvironmentOptions,
        connections: &[MmcifDepositedConnection],
    ) -> MmcifEnvironment {
        let map = &self.structure.document().atom_to_residue;
        let grid = Grid::new(query.points.clone(), options.cutoff_angstrom);
        // (instance, residue) -> nearest (distance, query row, neighbor row)
        let mut hits: BTreeMap<(usize, usize), (f64, usize, usize)> = BTreeMap::new();
        let mut close: HashSet<(usize, usize)> = HashSet::new();
        for (instance, chain) in chains.iter().enumerate() {
            let own_copy = query.instances.contains(&instance)
                || chain.operation_ids.as_slice() == query.operation_ids;
            for atom in &chain.atoms {
                let residue = map[atom.atom_index];
                if (own_copy && query.residues.contains(&residue))
                    || options
                        .neighbors
                        .as_ref()
                        .is_some_and(|allowed| !allowed.contains(atom.atom_index))
                    || !self.neighbor_allowed(residue, options)
                {
                    continue;
                }
                grid.for_each_within(atom.coordinates, |slot, distance| {
                    let key = (distance, query.rows[slot], atom.atom_index);
                    close.insert((instance, atom.atom_index));
                    hits.entry((instance, residue))
                        .and_modify(|best| {
                            if key < *best {
                                *best = key;
                            }
                        })
                        .or_insert(key);
                });
            }
        }
        annotate::build(self, chains, query, options, &hits, &close, connections)
    }
}

pub(super) fn nearest_distance(points: &[[f64; 3]], point: [f64; 3]) -> f64 {
    points
        .iter()
        .map(|&other| distance_between(other, point))
        .fold(f64::INFINITY, f64::min)
}
