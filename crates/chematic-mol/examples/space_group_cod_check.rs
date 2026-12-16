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
        let mut first_tag = i + 1;
        while trimmed.eq_ignore_ascii_case("loop_")
            && first_tag < lines.len()
            && (lines[first_tag].trim().is_empty()
                || lines[first_tag].trim_start().starts_with('#'))
        {
            first_tag += 1;
        }
        if trimmed.eq_ignore_ascii_case("loop_")
            && lines
                .get(first_tag)
                .is_some_and(|n| is_op_tag(n.split_whitespace().next().unwrap_or("")))
        {
            i = first_tag;
            while i < lines.len()
                && (is_op_tag(lines[i].split_whitespace().next().unwrap_or(""))
                    || lines[i].trim().is_empty()
                    || lines[i].trim_start().starts_with('#'))
            {
                i += 1;
            }
            // Data rows until the next tag, loop or block.
            while i < lines.len() {
                let t = lines[i].trim_start();
                let token = t.split_whitespace().next().unwrap_or("");
                if token.eq_ignore_ascii_case("stop_") {
                    i += 1;
                    break;
                }
                if t.starts_with('_')
                    || token.eq_ignore_ascii_case("loop_")
                    || token.to_ascii_lowercase().starts_with("data_")
                    || token.to_ascii_lowercase().starts_with("save_")
                    || token.eq_ignore_ascii_case("global_")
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

#[cfg(test)]
mod tests {
    use super::without_operations;

    #[test]
    fn removes_symmetry_loop_with_comments_between_rows() {
        let input = "data_x\nloop_\n# header comment\n_space_group_symop_id\n_space_group_symop_operation_xyz\n1 x,y,z\n# row comment\n2 -x,-y,-z\nloop_\n_atom_site_label\nC1\n";
        let result = without_operations(input);
        assert!(!result.contains("symop"));
        assert!(!result.contains("stop_"));
        assert!(!result.contains("-x,-y,-z"));
        assert!(result.contains("_atom_site_label\nC1"));
    }

    #[test]
    fn preserves_other_loops_after_symmetry_stop() {
        let input = "data_x\nloop_\n_space_group_symop_id\n1\nstop_ # done\n_cell_length_a 3\n";
        let result = without_operations(input);
        assert!(!result.contains("symop"));
        assert!(result.contains("_cell_length_a 3"));
    }

    #[test]
    fn preserves_following_save_frame() {
        let input = "data_x\nloop_\n_space_group_symop_id\n1\nsave_next\n_foo bar\nsave_\n";
        let result = without_operations(input);
        assert!(result.contains("save_next\n_foo bar\nsave_"));
    }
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
        if operations == 0 {
            println!(
                "{}",
                json!({
                    "file": path,
                    "status": "reference-incomplete",
                    "operations": operations,
                    "explicit_sites": explicit.structure.site_count(),
                })
            );
            continue;
        }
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
