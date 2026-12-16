//! Coordinate selection, CCD-backed ligand graphs and residue contacts.

mod connections;
mod contacts;
mod ligand_sdf;
pub mod polymer;

use std::collections::HashMap;

use chematic_core::{Element, Molecule};

use super::residues::{
    AuthorSequence, MmcifResidue, MmcifResidueDocument, MmcifResidueError, parse_residue_rows,
};
use super::{MmcifError, MmcifParseLimits, split_tag, validate_mmcif_input};
use crate::ccd::tokens::{Token, tokenize};
use crate::{CcdComponent, CcdError, CcdParseLimits};

pub use contacts::MmcifResidueContact;
pub use ligand_sdf::MmcifLigandSdf;

#[derive(Debug)]
#[non_exhaustive]
pub enum MmcifStructureError {
    Residues(MmcifResidueError),
    Ccd(CcdError),
    Syntax(String),
    ResidueIndex(usize),
    AlternateLocationRequired(Vec<String>),
    UnknownAlternateLocation(String),
    ComponentMismatch {
        residue: Option<String>,
        ccd: String,
    },
    AtomMismatch(usize),
    AmbiguousAtom(String),
    InvalidConnection(usize),
    InvalidCutoff,
    UnknownModel(i32),
    UnknownAssembly(String),
    ExpandedAtomLimit(usize),
    ChainInstanceIndex(usize),
    SameChain,
    UnknownChain(String),
    InvalidAlignment(String),
    /// A selection names a source atom row that the structure does not have.
    AtomIndex(usize),
    /// The operation needs at least one selected atom.
    EmptySelection,
    /// A ligand heavy atom has no deposited coordinates (CCD atom IDs).
    UnobservedHeavyAtoms(Vec<String>),
    /// The output writer refused the data.
    Output(String),
    /// The operation needs atoms of one model; the selection spans these.
    MultipleModels(Vec<i32>),
    /// No SASA radius for this source atom row (its element has none).
    SasaRadius(usize),
    /// SASA options out of range.
    InvalidSasaOptions(&'static str),
}

impl std::fmt::Display for MmcifStructureError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Residues(error) => error.fmt(f),
            Self::Ccd(error) => error.fmt(f),
            Self::Syntax(message) => write!(f, "invalid mmCIF: {message}"),
            Self::ResidueIndex(index) => write!(f, "mmCIF residue index {index} is out of range"),
            Self::AlternateLocationRequired(ids) => write!(
                f,
                "select one of the residue's alternate locations: {ids:?}"
            ),
            Self::UnknownAlternateLocation(id) => {
                write!(f, "the residue has no alternate location {id:?}")
            }
            Self::ComponentMismatch { residue, ccd } => write!(
                f,
                "residue component {residue:?} does not match CCD component {ccd:?}"
            ),
            Self::AtomMismatch(index) => write!(
                f,
                "source atom row {index} has no matching CCD atom or its element or charge disagrees"
            ),
            Self::AmbiguousAtom(id) => {
                write!(f, "CCD atom {id:?} maps to multiple selected atom rows")
            }
            Self::InvalidConnection(index) => {
                write!(f, "mmCIF struct_conn row {index} is malformed")
            }
            Self::ChainInstanceIndex(index) => {
                write!(f, "mmCIF chain instance index {index} is out of range")
            }
            Self::SameChain => write!(f, "choose distinct mmCIF chain instances"),
            Self::UnknownChain(id) => write!(f, "unknown mmCIF polymer chain {id:?}"),
            Self::InvalidAlignment(reason) => write!(f, "mmCIF chain alignment: {reason}"),
            Self::UnknownAssembly(id) => write!(f, "unknown or undefined mmCIF assembly {id:?}"),
            Self::ExpandedAtomLimit(limit) => {
                write!(f, "mmCIF coordinates exceed expanded atom limit {limit}")
            }
            Self::UnknownModel(model) => write!(f, "unknown mmCIF model {model}"),
            Self::InvalidCutoff => write!(f, "contact cutoff must be finite and positive"),
            Self::AtomIndex(index) => write!(f, "mmCIF atom row {index} is out of range"),
            Self::EmptySelection => write!(f, "the mmCIF atom selection is empty"),
            Self::UnobservedHeavyAtoms(ids) => {
                write!(f, "ligand heavy atoms have no coordinates: {ids:?}")
            }
            Self::Output(reason) => write!(f, "cannot write the structure: {reason}"),
            Self::MultipleModels(models) => {
                write!(
                    f,
                    "select atoms of one model; the selection spans models {models:?}"
                )
            }
            Self::SasaRadius(row) => write!(
                f,
                "no SASA radius for mmCIF atom row {row}: its element has none; leave it out of the selection"
            ),
            Self::InvalidSasaOptions(reason) => write!(f, "invalid SASA options: {reason}"),
        }
    }
}

impl std::error::Error for MmcifStructureError {}

/// One observed atom and its zero-based source atom_site row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MmcifObservation {
    pub atom_index: usize,
    pub coordinates: [f64; 3],
}

/// The isolated CCD graph with observations in graph atom order.
///
/// Missing entries include unobserved hydrogens and heavy atoms. Coordinates
/// come from atom_site. Covalent connection IDs describe deposited links
/// involving the selected residue that are outside the isolated graph.
#[derive(Clone)]
pub struct MmcifLigand {
    pub molecule: Molecule,
    pub alternate_location: Option<String>,
    pub observations: Vec<Option<MmcifObservation>>,
    pub missing_heavy_atom_ids: Vec<String>,
    pub covalent_connection_ids: Vec<String>,
    pub stereo_lost: bool,
}

/// Residues from the deposited coordinate set and its covalent-link records.
#[derive(Debug, Clone)]
pub struct MmcifStructure {
    document: MmcifResidueDocument,
    connections: Vec<connections::Connection>,
}

/// Parse the first mmCIF data block with the default resource limits.
pub fn parse_mmcif_structure(input: &str) -> Result<MmcifStructure, MmcifStructureError> {
    parse_mmcif_structure_with_limits(input, &MmcifParseLimits::default())
}

/// Parse with caller-specified mmCIF input and atom limits.
pub fn parse_mmcif_structure_with_limits(
    input: &str,
    limits: &MmcifParseLimits,
) -> Result<MmcifStructure, MmcifStructureError> {
    let tokens = structure_tokens(input, limits)?;
    structure_from_tokens(&tokens, limits, AuthorSequence::Numeric)
}

fn structure_tokens<'a>(
    input: &'a str,
    limits: &MmcifParseLimits,
) -> Result<Vec<Token<'a>>, MmcifStructureError> {
    validate_mmcif_input(input, limits)
        .map_err(|error| MmcifStructureError::Residues(error.into()))?;
    let mut tokens = tokenize(
        input,
        &CcdParseLimits {
            max_tokens: input.len(),
            ..CcdParseLimits::default()
        },
    )
    .map_err(|error| match error {
        CcdError::Invalid(message) => MmcifStructureError::Syntax(message),
        other => MmcifStructureError::Syntax(other.to_string()),
    })?;
    let end = tokens
        .iter()
        .enumerate()
        .filter(|(_, token)| {
            token.bare
                && token
                    .value
                    .get(..5)
                    .is_some_and(|prefix| prefix.eq_ignore_ascii_case("data_"))
        })
        .nth(1)
        .map_or(tokens.len(), |(index, _)| index);
    tokens.truncate(end);
    Ok(tokens)
}

fn structure_from_tokens(
    tokens: &[Token<'_>],
    limits: &MmcifParseLimits,
    author_sequence: AuthorSequence,
) -> Result<MmcifStructure, MmcifStructureError> {
    let document =
        read_residues(tokens, limits, author_sequence).map_err(MmcifStructureError::Residues)?;
    let connections = connections::parse(tokens)?;
    Ok(MmcifStructure {
        document,
        connections,
    })
}

fn read_residues(
    tokens: &[Token<'_>],
    limits: &MmcifParseLimits,
    author_sequence: AuthorSequence,
) -> Result<MmcifResidueDocument, MmcifResidueError> {
    let atom_site_field = |token: &Token<'_>| {
        let (category, field) = split_tag(token.value)?;
        (token.tag() && category.eq_ignore_ascii_case("atom_site"))
            .then(|| field.to_ascii_lowercase())
    };
    let start = tokens
        .windows(2)
        .position(|pair| pair[0].keyword("loop_") && atom_site_field(&pair[1]).is_some())
        .ok_or(MmcifError::NoAtomSiteLoop)?
        + 1;
    let headers: Vec<_> = tokens[start..].iter().map_while(atom_site_field).collect();
    let row_start = start + headers.len();
    let row_end = tokens[row_start..]
        .iter()
        .position(Token::control)
        .map_or(tokens.len(), |offset| row_start + offset);
    parse_residue_rows(
        &headers,
        tokens[row_start..row_end].chunks(headers.len()),
        tokens,
        limits,
        author_sequence,
    )
}

impl MmcifStructure {
    /// Inspect all source atoms, residues, and both identifier namespaces.
    pub fn document(&self) -> &MmcifResidueDocument {
        &self.document
    }

    /// Project a selected residue onto a CCD template. Atom names are matched
    /// by label (or author name when absent). Element and observed formal charge
    /// must agree. CCD stereochemistry loss requires explicit consent.
    pub fn extract_ligand(
        &self,
        residue_index: usize,
        component: &CcdComponent,
        alt_id: Option<&str>,
        allow_stereo_loss: bool,
    ) -> Result<MmcifLigand, MmcifStructureError> {
        let (residue, alt_id) = self.selection(residue_index, alt_id)?;
        let identity = &residue.identity;
        let component_id = identity
            .label_comp_id
            .as_ref()
            .or(identity.auth_comp_id.as_ref());
        if component_id != Some(&component.component_id) {
            return Err(MmcifStructureError::ComponentMismatch {
                residue: component_id.cloned(),
                ccd: component.component_id.clone(),
            });
        }
        let molecule = component
            .to_molecule(allow_stereo_loss)
            .map_err(MmcifStructureError::Ccd)?;
        let observations = self.match_observations(residue, alt_id, component)?;
        let missing_heavy_atom_ids = component
            .atoms
            .iter()
            .zip(&observations)
            .filter(|(atom, row)| row.is_none() && atom.element != "H")
            .map(|(atom, _)| atom.atom_id.clone())
            .collect();
        let covalent_connection_ids = self
            .connections
            .iter()
            .filter(|connection| connection.matches(identity, alt_id))
            .map(|connection| connection.id.clone())
            .collect();
        Ok(MmcifLigand {
            molecule,
            alternate_location: alt_id.map(str::to_owned),
            observations,
            missing_heavy_atom_ids,
            covalent_connection_ids,
            stereo_lost: component.has_unassigned_stereo(),
        })
    }

    fn match_observations(
        &self,
        residue: &MmcifResidue,
        alt_id: Option<&str>,
        component: &CcdComponent,
    ) -> Result<Vec<Option<MmcifObservation>>, MmcifStructureError> {
        let by_name: HashMap<_, _> = component
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.atom_id.as_str(), (index, atom)))
            .collect();
        let mut observations = vec![None; component.atoms.len()];
        for index in self.selected_indices(residue, alt_id) {
            let ids = &self.document.atom_ids[index];
            let source = &self.document.parsed.atoms[index];
            let (graph_index, template) = ids
                .label_atom_id
                .as_deref()
                .or(ids.auth_atom_id.as_deref())
                .and_then(|name| by_name.get(name))
                .ok_or(MmcifStructureError::AtomMismatch(index))?;
            if Element::from_symbol(&template.element) != Some(source.element)
                || source
                    .formal_charge
                    .is_some_and(|charge| Some(charge) != template.charge.map(i32::from))
            {
                return Err(MmcifStructureError::AtomMismatch(index));
            }
            let observation = MmcifObservation {
                atom_index: index,
                coordinates: [source.x, source.y, source.z],
            };
            if observations[*graph_index].replace(observation).is_some() {
                return Err(MmcifStructureError::AmbiguousAtom(template.atom_id.clone()));
            }
        }
        Ok(observations)
    }

    fn selection<'a>(
        &'a self,
        residue_index: usize,
        alt_id: Option<&'a str>,
    ) -> Result<(&'a MmcifResidue, Option<&'a str>), MmcifStructureError> {
        let residue = self
            .document
            .residues
            .get(residue_index)
            .ok_or(MmcifStructureError::ResidueIndex(residue_index))?;
        let mut locations: Vec<_> = residue
            .atom_indices
            .iter()
            .filter_map(|&index| self.document.atom_ids[index].alt_id.as_deref())
            .collect();
        locations.sort_unstable();
        locations.dedup();
        match alt_id {
            Some(location) if locations.contains(&location) => Ok((residue, alt_id)),
            Some(location) => Err(MmcifStructureError::UnknownAlternateLocation(
                location.to_owned(),
            )),
            None if locations.len() > 1 => Err(MmcifStructureError::AlternateLocationRequired(
                locations.into_iter().map(str::to_owned).collect(),
            )),
            None => Ok((residue, locations.first().copied())),
        }
    }

    fn selected_indices<'a>(
        &'a self,
        residue: &'a MmcifResidue,
        alt_id: Option<&'a str>,
    ) -> impl Iterator<Item = usize> + 'a {
        residue.atom_indices.iter().copied().filter(move |&index| {
            self.document.atom_ids[index]
                .alt_id
                .as_deref()
                .is_none_or(|code| Some(code) == alt_id)
        })
    }
}
