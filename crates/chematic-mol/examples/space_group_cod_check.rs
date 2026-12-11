//! For each CIF that lists symmetry operations, compare the unit cell built
//! from that list with the cell built from the declared space group alone
//! (the operation loops removed). One JSON line per file.
//!
//! `cargo run --release -p chematic-mol --features crystal --example
//! space_group_cod_check -- FILE...`

use chematic_crystal::{PeriodicStructure, minimum_image};
use chematic_mol::cif::{
    CifSymmetryStatus, parse_cif_periodic_structure, parse_cif_periodic_structure_with_space_group,
};
use serde_json::json;

/// Drop every loop whose first tag is a symmetry-operation tag, and any
/// standalone operation item.
fn without_operations(text: &str) -> String {
    let is_op_tag = |t: &str| {
        let t = t.to_ascii_lowercase();
        t.starts_with("_space_group_symop") || t.starts_with("_symmetry_equiv")
    };
    let lines: Vec<&str> = text.lines().collect();
    let mut out = Vec::with_capacity(lines.len());
    let mut i = 0;
    while i < lines.len() {
        let trimmed = lines[i].trim();
        if trimmed.eq_ignore_ascii_case("loop_")
            && lines
                .get(i + 1)
                .is_some_and(|n| is_op_tag(n.split_whitespace().next().unwrap_or("")))
        {
            i += 1;
            while i < lines.len() && is_op_tag(lines[i].split_whitespace().next().unwrap_or("")) {
                i += 1;
            }
            // Data rows until the next tag, loop or block.
            while i < lines.len() {
                let t = lines[i].trim_start();
                if t.starts_with('_')
                    || t.to_ascii_lowercase().starts_with("loop_")
                    || t.to_ascii_lowercase().starts_with("data_")
                    || t.starts_with('#')
                {
                    break;
                }
                i += 1;
            }
            continue;
        }
        if is_op_tag(trimmed.split_whitespace().next().unwrap_or("")) {
            i += 1;
            continue;
        }
        out.push(lines[i]);
        i += 1;
    }
    out.join("\n")
}

/// Every site of `a` has a site of `b` with the same species within 0.01 Å,
/// and the counts match.
fn same_cell(a: &PeriodicStructure, b: &PeriodicStructure) -> bool {
    if a.site_count() != b.site_count() {
        return false;
    }
    let key = |s: &chematic_crystal::PeriodicSite| {
        let mut v: Vec<(&str, u64)> = s
            .species
            .iter()
            .map(|sp| {
                (
                    sp.element.symbol(),
                    (sp.occupancy.value() * 1e4).round() as u64,
                )
            })
            .collect();
        v.sort();
        v
    };
    let mut used = vec![false; b.site_count()];
    for sa in a.sites() {
        let found = b.sites().iter().enumerate().position(|(j, sb)| {
            !used[j] && key(sa) == key(sb) && {
                let d = minimum_image(a.lattice(), sa.fractional, sb.fractional).cartesian;
                (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() < 0.01
            }
        });
        match found {
            Some(j) => used[j] = true,
            None => return false,
        }
    }
    true
}

fn main() {
    for path in std::env::args().skip(1) {
        let text = match std::fs::read(&path) {
            Ok(b) => String::from_utf8_lossy(&b).into_owned(),
            Err(e) => {
                println!("{}", json!({"file": path, "error": e.to_string()}));
                continue;
            }
        };
        let explicit = match parse_cif_periodic_structure(&text) {
            Ok(r) => r,
            Err(e) => {
                println!(
                    "{}",
                    json!({"file": path, "status": "explicit-error", "error": e.to_string()})
                );
                continue;
            }
        };
        let operations = match &explicit.symmetry {
            CifSymmetryStatus::ExpandedExplicitOperations {
                operation_count, ..
            } => *operation_count,
            CifSymmetryStatus::P1 => 1,
            _ => 0,
        };
        let stripped = without_operations(&text);
        let line = match parse_cif_periodic_structure_with_space_group(&stripped) {
            Err(e) => json!({
                "file": path,
                "status": "table-refused",
                "operations": operations,
                "error": e.to_string(),
            }),
            Ok(table) => {
                let table_ops = match &table.symmetry {
                    CifSymmetryStatus::ExpandedExplicitOperations {
                        operation_count, ..
                    } => *operation_count,
                    CifSymmetryStatus::P1 => 1,
                    _ => 0,
                };
                let status = if table_ops == 0 || (table_ops == 1 && operations > 1) {
                    "table-no-group"
                } else if same_cell(&explicit.structure, &table.structure) {
                    "equal"
                } else {
                    "different"
                };
                json!({
                    "file": path,
                    "status": status,
                    "operations": operations,
                    "table_operations": table_ops,
                    "explicit_sites": explicit.structure.site_count(),
                    "table_sites": table.structure.site_count(),
                })
            }
        };
        println!("{line}");
    }
}
