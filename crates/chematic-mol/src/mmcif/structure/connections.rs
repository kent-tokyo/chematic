//! Deposited covalent connections in PDBx/mmCIF struct_conn.

use crate::ccd::tokens::Token;
use crate::mmcif::{is_cif_placeholder, residues::MmcifResidueIdentity, split_tag};

use super::MmcifStructureError;

#[derive(Debug, Clone)]
struct Partner {
    label_asym_id: Option<String>,
    auth_asym_id: Option<String>,
    label_comp_id: Option<String>,
    auth_comp_id: Option<String>,
    label_seq_id: Option<i64>,
    auth_seq_id: Option<String>,
    insertion_code: Option<String>,
    alt_id: Option<String>,
}

#[derive(Debug, Clone)]
pub(super) struct Connection {
    pub(super) id: String,
    partners: Vec<Partner>,
}

impl Connection {
    pub(super) fn matches(&self, id: &MmcifResidueIdentity, alt_id: Option<&str>) -> bool {
        self.partners.iter().any(|partner| {
            // Omitted partner fields may make the deposited record ambiguous.
            // In that case report every compatible residue, including a
            // possible missing coordinate for the linked atom.
            [
                (&partner.label_asym_id, &id.label_asym_id),
                (&partner.auth_asym_id, &id.auth_asym_id),
                (&partner.label_comp_id, &id.label_comp_id),
                (&partner.auth_comp_id, &id.auth_comp_id),
                (&partner.auth_seq_id, &id.auth_seq_id),
                (&partner.insertion_code, &id.insertion_code),
            ]
            .into_iter()
            .all(|(field, actual)| field.as_ref().is_none_or(|v| actual.as_ref() == Some(v)))
                && partner
                    .label_seq_id
                    .is_none_or(|v| id.label_seq_id == Some(v))
                && partner
                    .alt_id
                    .as_deref()
                    .is_none_or(|v| alt_id.is_none_or(|a| a == v))
        })
    }
}

fn field(token: &Token<'_>) -> Option<String> {
    (!token.bare || !is_cif_placeholder(token.value)).then(|| token.value.to_owned())
}

fn read_row(
    headers: &[String],
    row: &[Token<'_>],
    index: usize,
) -> Result<Option<Connection>, MmcifStructureError> {
    let get = |key: &str| {
        headers
            .iter()
            .position(|field| field == key)
            .and_then(|i| field(&row[i]))
    };
    let invalid = || MmcifStructureError::InvalidConnection(index);
    let kind = get("conn_type_id")
        .ok_or_else(invalid)?
        .to_ascii_lowercase();
    if kind != "disulf" && !kind.starts_with("covale") {
        return Ok(None);
    }
    let id = get("id").ok_or_else(invalid)?;
    let mut partners = Vec::new();
    for n in 1..=3 {
        let partner_field = |key: &str| {
            get(&format!("ptnr{n}_{key}")).or_else(|| get(&format!("pdbx_ptnr{n}_{key}")))
        };
        let partner = Partner {
            label_asym_id: partner_field("label_asym_id"),
            auth_asym_id: partner_field("auth_asym_id"),
            label_comp_id: partner_field("label_comp_id"),
            auth_comp_id: partner_field("auth_comp_id"),
            label_seq_id: partner_field("label_seq_id")
                .map(|s| s.parse().map_err(|_| invalid()))
                .transpose()?,
            auth_seq_id: partner_field("auth_seq_id"),
            insertion_code: partner_field("pdb_ins_code"),
            alt_id: partner_field("label_alt_id").or_else(|| partner_field("auth_alt_id")),
        };
        if partner.label_asym_id.is_some() || partner.auth_asym_id.is_some() {
            partners.push(partner);
        } else if n <= 2 {
            return Err(invalid());
        }
    }
    Ok(Some(Connection { id, partners }))
}

fn connection_field(token: &Token<'_>) -> Option<String> {
    let (category, name) = split_tag(token.value)?;
    (token.tag() && category.eq_ignore_ascii_case("struct_conn")).then(|| name.to_ascii_lowercase())
}

pub(super) fn parse(tokens: &[Token<'_>]) -> Result<Vec<Connection>, MmcifStructureError> {
    let mut result = Vec::new();
    let mut single_headers = Vec::new();
    let mut single_values = Vec::new();
    let mut i = 0;
    while let Some(token) = tokens.get(i) {
        i += 1;
        if token.keyword("loop_") {
            let headers_start = i;
            while tokens.get(i).is_some_and(Token::tag) {
                i += 1;
            }
            let headers: Vec<_> = tokens[headers_start..i]
                .iter()
                .map(connection_field)
                .collect();
            if !headers.iter().any(Option::is_some) {
                while tokens.get(i).is_some_and(|token| !token.control()) {
                    i += 1;
                }
                continue;
            }
            let fields: Option<Vec<_>> = headers.into_iter().collect();
            let fields = fields.ok_or(MmcifStructureError::InvalidConnection(0))?;
            i += read_loop(&fields, &tokens[i..], &mut result)?;
        } else if let Some(field) = connection_field(token) {
            let value = tokens
                .get(i)
                .filter(|token| !token.control())
                .ok_or(MmcifStructureError::InvalidConnection(0))?;
            single_headers.push(field);
            single_values.push(*value);
            i += 1;
        }
    }
    if !single_headers.is_empty()
        && let Some(connection) = read_row(&single_headers, &single_values, 0)?
    {
        result.push(connection);
    }
    Ok(result)
}

fn read_loop(
    fields: &[String],
    values: &[Token<'_>],
    result: &mut Vec<Connection>,
) -> Result<usize, MmcifStructureError> {
    let count = values
        .iter()
        .position(Token::control)
        .unwrap_or(values.len());
    let rows = values[..count].chunks_exact(fields.len());
    if !rows.remainder().is_empty() {
        return Err(MmcifStructureError::InvalidConnection(count / fields.len()));
    }
    for (index, row) in rows.enumerate() {
        if let Some(connection) = read_row(fields, row, index)? {
            result.push(connection);
        }
    }
    Ok(count)
}
