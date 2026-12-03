//! Atom-level references from the deposited struct_conn category.

use std::collections::HashMap;

use super::{MmcifMacromolecule, MmcifStructureError, tables};
use crate::{MmcifResidueDocument, MmcifResidueIdentity, ccd::tokens::Token};

const CATEGORY: &str = "struct_conn";

/// One partner as specified in a deposited struct_conn row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifConnectionPartner {
    /// One-based partner number in the row (ptnr1, ptnr2 or ptnr3).
    pub number: usize,
    pub label_asym_id: Option<String>,
    pub auth_asym_id: Option<String>,
    pub label_comp_id: Option<String>,
    pub auth_comp_id: Option<String>,
    pub label_seq_id: Option<i64>,
    pub auth_seq_id: Option<String>,
    pub insertion_code: Option<String>,
    pub label_atom_id: Option<String>,
    pub auth_atom_id: Option<String>,
    pub alt_id: Option<String>,
    /// Deposited crystallographic symmetry code, if supplied.
    pub symmetry: Option<String>,
}

impl MmcifConnectionPartner {
    /// True for explicitly nonidentity symmetry, false for 1 and 1_555, or None
    /// when the row does not specify symmetry.
    pub fn requires_symmetry(&self) -> Option<bool> {
        self.symmetry
            .as_deref()
            .map(|value| !matches!(value, "1" | "1_555"))
    }

    fn matches_residue(&self, identity: &MmcifResidueIdentity) -> bool {
        [
            (&self.label_asym_id, &identity.label_asym_id),
            (&self.auth_asym_id, &identity.auth_asym_id),
            (&self.label_comp_id, &identity.label_comp_id),
            (&self.auth_comp_id, &identity.auth_comp_id),
            (&self.auth_seq_id, &identity.auth_seq_id),
            (&self.insertion_code, &identity.insertion_code),
        ]
        .into_iter()
        .all(|(expected, observed)| {
            expected
                .as_ref()
                .is_none_or(|v| Some(v) == observed.as_ref())
        }) && self
            .label_seq_id
            .is_none_or(|expected| Some(expected) == identity.label_seq_id)
    }

    fn read(
        row: &tables::Row<'_, '_>,
        number: usize,
        columns: &[[Option<usize>; 2]; 12],
    ) -> Result<Option<Self>, MmcifStructureError> {
        let field = |index: usize| {
            row.get_at(columns[index][0])
                .or_else(|| row.get_at(columns[index][1]))
        };
        let label_seq_id = field(0)
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| tables::invalid(CATEGORY, "partner label_seq_id"))
            })
            .transpose()?;
        let partner = Self {
            number,
            label_asym_id: field(1).map(str::to_owned),
            auth_asym_id: field(2).map(str::to_owned),
            label_comp_id: field(3).map(str::to_owned),
            auth_comp_id: field(4).map(str::to_owned),
            label_seq_id,
            auth_seq_id: field(5).map(str::to_owned),
            insertion_code: field(6).map(str::to_owned),
            label_atom_id: field(7).map(str::to_owned),
            auth_atom_id: field(8).map(str::to_owned),
            alt_id: field(9).or_else(|| field(10)).map(str::to_owned),
            symmetry: field(11).map(str::to_owned),
        };
        // The primary partners always exist as references. An optional third
        // partner is present only when the row supplies an identity field.
        let present = number <= 2
            || partner.label_asym_id.is_some()
            || partner.auth_asym_id.is_some()
            || partner.label_comp_id.is_some()
            || partner.auth_comp_id.is_some()
            || partner.label_seq_id.is_some()
            || partner.auth_seq_id.is_some()
            || partner.label_atom_id.is_some()
            || partner.auth_atom_id.is_some();
        Ok(present.then_some(partner))
    }
}

/// A partner and its candidate atom_site rows in the selected deposited model.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifConnectionEndpoint {
    pub partner: MmcifConnectionPartner,
    /// Zero-based source atom rows in file order before any symmetry operation.
    /// An empty list indicates a missing match. Multiple rows indicate ambiguity.
    pub atom_indices: Vec<usize>,
}

/// An atom-level connection from the deposited structure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifDepositedConnection {
    /// Zero-based struct_conn row index.
    pub source_index: usize,
    pub id: String,
    pub kind: String,
    pub endpoints: Vec<MmcifConnectionEndpoint>,
}

#[derive(Debug, Clone)]
pub(super) struct Connection {
    id: String,
    kind: String,
    partners: Vec<MmcifConnectionPartner>,
}

pub(super) fn read(tokens: &[Token<'_>]) -> Result<Vec<Connection>, MmcifStructureError> {
    let tables = tables::read(tokens, &[CATEGORY])?;
    let Some(table) = tables.get(CATEGORY) else {
        return Ok(Vec::new());
    };
    let fields = [
        "label_seq_id",
        "label_asym_id",
        "auth_asym_id",
        "label_comp_id",
        "auth_comp_id",
        "auth_seq_id",
        "pdb_ins_code",
        "label_atom_id",
        "auth_atom_id",
        "label_alt_id",
        "auth_alt_id",
        "symmetry",
    ];
    let Some(first) = table.rows(CATEGORY).next() else {
        return Ok(Vec::new());
    };
    let columns: Vec<_> = (1..=3)
        .map(|number| {
            fields.map(|field| {
                [
                    first.index(&format!("ptnr{number}_{field}")),
                    first.index(&format!("pdbx_ptnr{number}_{field}")),
                ]
            })
        })
        .collect();
    table
        .rows(CATEGORY)
        .map(|row| {
            let mut partners = Vec::with_capacity(3);
            for number in 1..=3 {
                partners.extend(MmcifConnectionPartner::read(
                    &row,
                    number,
                    &columns[number - 1],
                )?);
            }
            Ok(Connection {
                id: row.require("id")?.to_owned(),
                kind: row.require("conn_type_id")?.to_owned(),
                partners,
            })
        })
        .collect()
}

#[derive(Default)]
struct ResidueIndex<'a> {
    label: HashMap<(&'a str, Option<i64>), Vec<usize>>,
    author: HashMap<(&'a str, Option<&'a str>), Vec<usize>>,
}

impl<'a> ResidueIndex<'a> {
    fn add(&mut self, index: usize, identity: &'a MmcifResidueIdentity) {
        if let Some(chain) = identity.label_asym_id.as_deref() {
            self.label.entry((chain, None)).or_default().push(index);
            if let Some(position) = identity.label_seq_id {
                self.label
                    .entry((chain, Some(position)))
                    .or_default()
                    .push(index);
            }
        }
        if let Some(chain) = identity.auth_asym_id.as_deref() {
            self.author.entry((chain, None)).or_default().push(index);
            if let Some(position) = identity.auth_seq_id.as_deref() {
                self.author
                    .entry((chain, Some(position)))
                    .or_default()
                    .push(index);
            }
        }
    }

    fn candidates<'b>(&'b self, partner: &'b MmcifConnectionPartner) -> &'b [usize] {
        match (
            partner.label_asym_id.as_deref(),
            partner.auth_asym_id.as_deref(),
        ) {
            (Some(chain), _) if partner.label_seq_id.is_some() => {
                self.label.get(&(chain, partner.label_seq_id))
            }
            (_, Some(chain)) if partner.auth_seq_id.is_some() => {
                self.author.get(&(chain, partner.auth_seq_id.as_deref()))
            }
            (Some(chain), _) => self.label.get(&(chain, None)),
            (None, Some(chain)) => self.author.get(&(chain, None)),
            (None, None) => None,
        }
        .map_or(&[], Vec::as_slice)
    }
}

impl MmcifMacromolecule {
    /// Resolve deposited connections against one model. With a source residue
    /// index, include only rows that identify that residue, even if its named
    /// atom is missing. A symmetry-related partner refers to the original atom
    /// row to which the crystallographic operation would be applied.
    pub fn deposited_connections(
        &self,
        model_num: i32,
        residue_index: Option<usize>,
    ) -> Result<Vec<MmcifDepositedConnection>, MmcifStructureError> {
        let doc = self.structure.document();
        if !doc
            .parsed
            .atoms
            .iter()
            .any(|atom| atom.model_num == model_num)
        {
            return Err(MmcifStructureError::UnknownModel(model_num));
        }
        let selected = residue_index
            .map(|index| {
                doc.residues
                    .get(index)
                    .filter(|residue| residue.identity.model_num == model_num)
                    .ok_or(MmcifStructureError::ResidueIndex(index))
            })
            .transpose()?;
        let mut index = ResidueIndex::default();
        for (source_index, residue) in doc.residues.iter().enumerate() {
            if residue.identity.model_num == model_num {
                index.add(source_index, &residue.identity);
            }
        }
        Ok(self
            .connections
            .iter()
            .enumerate()
            .filter(|(_, connection)| {
                selected.is_none_or(|residue| {
                    connection.partners.iter().any(|partner| {
                        (partner.label_asym_id.is_some() || partner.auth_asym_id.is_some())
                            && partner.matches_residue(&residue.identity)
                    })
                })
            })
            .map(|(source_index, connection)| MmcifDepositedConnection {
                source_index,
                id: connection.id.clone(),
                kind: connection.kind.clone(),
                endpoints: connection
                    .partners
                    .iter()
                    .map(|partner| MmcifConnectionEndpoint {
                        partner: partner.clone(),
                        atom_indices: resolve(doc, &index, partner),
                    })
                    .collect(),
            })
            .collect())
    }
}

fn resolve(
    doc: &MmcifResidueDocument,
    index: &ResidueIndex<'_>,
    partner: &MmcifConnectionPartner,
) -> Vec<usize> {
    if partner.label_atom_id.is_none() && partner.auth_atom_id.is_none() {
        return Vec::new();
    }
    let mut atoms: Vec<_> = index
        .candidates(partner)
        .iter()
        .copied()
        .map(|i| &doc.residues[i])
        .filter(|residue| partner.matches_residue(&residue.identity))
        .flat_map(|residue| residue.atom_indices.iter().copied())
        .filter(|&i| {
            let atom = &doc.atom_ids[i];
            partner
                .label_atom_id
                .as_ref()
                .is_none_or(|v| Some(v) == atom.label_atom_id.as_ref())
                && partner
                    .auth_atom_id
                    .as_ref()
                    .is_none_or(|v| Some(v) == atom.auth_atom_id.as_ref())
                && partner
                    .alt_id
                    .as_ref()
                    .is_none_or(|v| Some(v) == atom.alt_id.as_ref())
        })
        .collect();
    atoms.sort_unstable();
    atoms
}
