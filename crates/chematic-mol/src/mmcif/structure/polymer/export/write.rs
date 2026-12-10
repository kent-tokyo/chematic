//! mmCIF text for an export, keeping label and author identifiers apart.

use std::fmt::Write as _;

use super::MmcifExport;
use crate::mmcif::{numeric_token, quote_cif_value};

const ATOM_SITE: [&str; 21] = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "pdbx_formal_charge",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
];

const PARTNER: [&str; 10] = [
    "ptnr{}_label_asym_id",
    "ptnr{}_label_comp_id",
    "ptnr{}_label_seq_id",
    "ptnr{}_label_atom_id",
    "pdbx_ptnr{}_label_alt_id",
    "pdbx_ptnr{}_PDB_ins_code",
    "ptnr{}_auth_asym_id",
    "ptnr{}_auth_comp_id",
    "ptnr{}_auth_seq_id",
    "ptnr{}_symmetry",
];

fn text(value: Option<&str>, missing: &str) -> String {
    value.map_or_else(|| missing.to_owned(), quote_cif_value)
}

pub(super) fn mmcif(export: &MmcifExport, data_block_name: &str) -> String {
    let document = &export.document;
    let mut out = format!("data_{data_block_name}\n#\n");
    if let Some(cell) = &document.parsed.cell {
        for (name, value) in [
            ("length_a", cell.a),
            ("length_b", cell.b),
            ("length_c", cell.c),
            ("angle_alpha", cell.alpha),
            ("angle_beta", cell.beta),
            ("angle_gamma", cell.gamma),
        ] {
            let _ = writeln!(out, "_cell.{name} {}", numeric_token(value));
        }
        out.push_str("#\n");
    }
    if let Some(group) = &document.parsed.space_group {
        let _ = writeln!(
            out,
            "_symmetry.space_group_name_H-M {}\n#",
            quote_cif_value(group)
        );
    }
    out.push_str("loop_\n");
    for column in ATOM_SITE {
        let _ = writeln!(out, "_atom_site.{column}");
    }
    for (index, atom) in document.parsed.atoms.iter().enumerate() {
        let residue = &document.residues[document.atom_to_residue[index]].identity;
        let ids = &document.atom_ids[index];
        let fields = [
            quote_cif_value(&atom.group_pdb),
            atom.serial.to_string(),
            atom.element.symbol().to_owned(),
            text(ids.label_atom_id.as_deref(), "?"),
            text(ids.alt_id.as_deref(), "."),
            text(residue.label_comp_id.as_deref(), "?"),
            text(residue.label_asym_id.as_deref(), "?"),
            text(residue.entity_id.as_deref(), "?"),
            residue
                .label_seq_id
                .map_or_else(|| ".".to_owned(), |id| id.to_string()),
            text(residue.insertion_code.as_deref(), "?"),
            numeric_token(atom.x),
            numeric_token(atom.y),
            numeric_token(atom.z),
            numeric_token(atom.occupancy),
            numeric_token(atom.b_iso),
            atom.formal_charge
                .map_or_else(|| "?".to_owned(), |charge| charge.to_string()),
            text(residue.auth_seq_id.as_deref(), "?"),
            text(residue.auth_comp_id.as_deref(), "?"),
            text(residue.auth_asym_id.as_deref(), "?"),
            text(ids.auth_atom_id.as_deref(), "?"),
            residue.model_num.to_string(),
        ];
        out.push_str(&fields.join(" "));
        out.push('\n');
    }
    out.push_str("#\n");
    struct_conn(export, &mut out);
    out
}

fn struct_conn(export: &MmcifExport, out: &mut String) {
    if export.connections.is_empty() {
        return;
    }
    let document = &export.document;
    out.push_str("loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n");
    for partner in 1..=2 {
        for column in PARTNER {
            let _ = writeln!(
                out,
                "_struct_conn.{}",
                column.replace("{}", &partner.to_string())
            );
        }
    }
    for connection in &export.connections {
        let mut fields = vec![
            quote_cif_value(&connection.id),
            quote_cif_value(&connection.kind),
        ];
        for &atom in &connection.atom_indices {
            let residue = &document.residues[document.atom_to_residue[atom]].identity;
            let ids = &document.atom_ids[atom];
            fields.extend([
                text(residue.label_asym_id.as_deref(), "?"),
                text(residue.label_comp_id.as_deref(), "?"),
                residue
                    .label_seq_id
                    .map_or_else(|| ".".to_owned(), |id| id.to_string()),
                text(ids.label_atom_id.as_deref(), "?"),
                text(ids.alt_id.as_deref(), "?"),
                text(residue.insertion_code.as_deref(), "?"),
                text(residue.auth_asym_id.as_deref(), "?"),
                text(residue.auth_comp_id.as_deref(), "?"),
                text(residue.auth_seq_id.as_deref(), "?"),
                "1_555".to_owned(),
            ]);
        }
        out.push_str(&fields.join(" "));
        out.push('\n');
    }
    out.push_str("#\n");
}
