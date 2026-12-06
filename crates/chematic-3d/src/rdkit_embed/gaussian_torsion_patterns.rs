//! Experimental Gaussian torsion-pattern matching from RDKit 2026.09.3.
//!
//! This reports the experimental-pattern stage with basic knowledge disabled.
//! It does not add the forced amide, aromatic-ring, or other basic-knowledge
//! terms, and does not implement ETKDGv4 embedding. The input is an
//! RDKit-compatible molecular view; atom and bond indices refer to that view.
//!
//! The SMARTS and Gaussian parameters are derived from RDKit's
//! `gaussTorsionPreferences_v4*.h` (Copyright 2026 ETH Zurich and RDKit
//! contributors, BSD-3-Clause); see `THIRD_PARTY_NOTICES.md`.

use std::sync::OnceLock;

use chematic_smarts::QueryMolecule;
use chematic_smiles::RdkitMolView;

use super::etk::{bond_ring_counts, excluded_fused_ring_bonds};
use super::gaussian_torsion::{GaussianPeak, GaussianTorsionProfile};
use super::substruct::{Target, substruct_match};

/// A single matched experimental Gaussian parameter and its atom indices.
#[derive(Clone, Debug, PartialEq)]
pub struct GaussianTorsionMatch {
    pub bond_index: usize,
    /// Index in the concatenation regular, optional small-ring, optional macrocycle.
    pub parameter_index: usize,
    pub smarts: String,
    pub atoms: [usize; 4],
    pub peaks: Vec<GaussianPeak>,
}

/// Failure to parse or apply the bundled Gaussian parameter table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GaussianPatternError(pub String);

impl std::fmt::Display for GaussianPatternError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Gaussian torsion pattern error: {}", self.0)
    }
}
impl std::error::Error for GaussianPatternError {}

struct Pattern {
    smarts: String,
    query: QueryMolecule,
    atom_map: [usize; 4],
    peaks: Vec<GaussianPeak>,
}

fn parse_table(data: &str) -> Result<Vec<Pattern>, GaussianPatternError> {
    let mut patterns = Vec::new();
    for (line_number, line) in data.lines().enumerate() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 4 {
            return Err(GaussianPatternError(format!(
                "line {} has invalid fields",
                line_number + 1
            )));
        }
        let query = chematic_smarts::parse_smarts(fields[0].trim())
            .map_err(|e| GaussianPatternError(format!("line {}: {e:?}", line_number + 1)))?;
        let mut atom_map = [usize::MAX; 4];
        for (i, atom) in query.atoms.iter().enumerate() {
            if let Some(map) = atom.atom_map
                && (1..=4).contains(&map)
            {
                let slot = usize::from(map) - 1;
                if atom_map[slot] != usize::MAX {
                    return Err(GaussianPatternError(format!(
                        "line {}: duplicate atom map",
                        line_number + 1
                    )));
                }
                atom_map[slot] = i;
            }
        }
        if atom_map.contains(&usize::MAX) {
            return Err(GaussianPatternError(format!(
                "line {}: missing atom map",
                line_number + 1
            )));
        }
        let numbers = |field: &str| -> Result<Vec<f64>, GaussianPatternError> {
            field
                .split(',')
                .map(|v| {
                    v.parse::<f64>().map_err(|_| {
                        GaussianPatternError(format!(
                            "line {}: invalid coefficient",
                            line_number + 1
                        ))
                    })
                })
                .collect()
        };
        let heights = numbers(fields[1])?;
        let positions = numbers(fields[2])?;
        let widths = numbers(fields[3])?;
        if heights.is_empty() || heights.len() != positions.len() || heights.len() != widths.len() {
            return Err(GaussianPatternError(format!(
                "line {}: unequal coefficient counts",
                line_number + 1
            )));
        }
        let peaks: Vec<_> = heights
            .into_iter()
            .zip(positions)
            .zip(widths)
            .map(|((height, position), width)| GaussianPeak {
                height,
                position,
                width,
            })
            .collect();
        GaussianTorsionProfile::new(peaks.clone())
            .map_err(|error| GaussianPatternError(format!("line {}: {error}", line_number + 1)))?;
        patterns.push(Pattern {
            smarts: fields[0].to_owned(),
            query,
            atom_map,
            peaks,
        });
    }
    Ok(patterns)
}

fn table(
    data: &'static str,
    slot: &'static OnceLock<Result<Vec<Pattern>, GaussianPatternError>>,
) -> Result<&'static [Pattern], GaussianPatternError> {
    slot.get_or_init(|| parse_table(data))
        .as_deref()
        .map_err(Clone::clone)
}

/// Match the ETversion 4 experimental torsion table, without basic knowledge.
///
/// Selection follows RDKit's table order and retains the first match per
/// eligible central bond. Ring exclusions and a 1,000-match per-pattern limit
/// follow the existing RDKit-compatible torsion matcher. This function does
/// not perform minimization or certify conformer quality.
pub fn match_v4_experimental_torsions(
    view: &RdkitMolView,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
) -> Result<Vec<GaussianTorsionMatch>, GaussianPatternError> {
    let mut done = vec![false; view.num_bonds()];
    match_v4_experimental_torsions_with_done(
        view,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        &mut done,
    )
}

pub(super) fn match_v4_experimental_torsions_with_done(
    view: &RdkitMolView,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    done: &mut [bool],
) -> Result<Vec<GaussianTorsionMatch>, GaussianPatternError> {
    static REGULAR: OnceLock<Result<Vec<Pattern>, GaussianPatternError>> = OnceLock::new();
    static SMALL: OnceLock<Result<Vec<Pattern>, GaussianPatternError>> = OnceLock::new();
    static MACRO: OnceLock<Result<Vec<Pattern>, GaussianPatternError>> = OnceLock::new();
    let mut tables = vec![table(
        include_str!("gaussian_torsion_data/regular.tsv"),
        &REGULAR,
    )?];
    if use_small_ring_torsions {
        tables.push(table(
            include_str!("gaussian_torsion_data/smallrings.tsv"),
            &SMALL,
        )?);
    }
    if use_macrocycle_torsions {
        tables.push(table(
            include_str!("gaussian_torsion_data/macrocycles.tsv"),
            &MACRO,
        )?);
    }
    let target = Target::new(view);
    let excluded = excluded_fused_ring_bonds(view);
    let rings = bond_ring_counts(view);
    if done.len() != view.num_bonds() {
        return Err(GaussianPatternError(
            "incorrect done-bond vector length".into(),
        ));
    }
    let mut result = Vec::new();
    let mut offset = 0;
    for patterns in tables {
        for (index, parameter) in patterns.iter().enumerate() {
            for matched in substruct_match(&target, &parameter.query) {
                let atoms = parameter.atom_map.map(|i| matched[i]);
                let Some(bond_index) = view.bond_between(atoms[1], atoms[2]) else {
                    return Err(GaussianPatternError(
                        "matched central atoms have no bond".into(),
                    ));
                };
                if excluded[bond_index] || rings[bond_index] > 3 {
                    done[bond_index] = true;
                }
                if !done[bond_index] {
                    done[bond_index] = true;
                    result.push(GaussianTorsionMatch {
                        bond_index,
                        parameter_index: offset + index,
                        smarts: parameter.smarts.clone(),
                        atoms,
                        peaks: parameter.peaks.clone(),
                    });
                }
            }
        }
        offset += patterns.len();
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    #[test]
    fn bundled_tables_parse_and_match_all_wheel_profile_parameters() {
        let expected: Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion/rdkit-v4-all-profiles.json"
        ))
        .unwrap();
        let mut actual = Vec::new();
        for (data, count) in [
            (include_str!("gaussian_torsion_data/regular.tsv"), 365),
            (include_str!("gaussian_torsion_data/smallrings.tsv"), 101),
            (include_str!("gaussian_torsion_data/macrocycles.tsv"), 367),
        ] {
            let patterns = parse_table(data).unwrap();
            assert_eq!(patterns.len(), count);
            actual.extend(patterns);
        }
        let rows = expected["rows"].as_array().unwrap();
        assert_eq!(actual.len(), rows.len());
        for (pattern, row) in actual.iter().zip(rows) {
            let values = &row["profile"];
            let expected_peaks: Vec<_> = values["heights"]
                .as_array()
                .unwrap()
                .iter()
                .zip(values["positions"].as_array().unwrap())
                .zip(values["widths"].as_array().unwrap())
                .map(|((h, p), w)| GaussianPeak {
                    height: h.as_f64().unwrap(),
                    position: p.as_f64().unwrap(),
                    width: w.as_f64().unwrap(),
                })
                .collect();
            assert_eq!(pattern.peaks, expected_peaks, "{}", pattern.smarts);
        }
    }

    #[test]
    fn matches_pinned_rdkit_patterns_on_selected_molecules() {
        let rows: Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion-patterns/rdkit-2026.09.3-selected.json"
        ))
        .unwrap();
        for row in rows.as_array().unwrap() {
            let smiles = row["smiles"].as_str().unwrap();
            let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let view = chematic_smiles::rdkit_mol_view(&molecule).unwrap();
            for mode in row["modes"].as_array().unwrap() {
                let actual = match_v4_experimental_torsions(
                    &view,
                    mode["small"].as_bool().unwrap(),
                    mode["macro"].as_bool().unwrap(),
                )
                .unwrap();
                let actual: Vec<_> = actual
                    .into_iter()
                    .map(|m| {
                        json!({
                            "bondIndex":m.bond_index,"torsionIndex":m.parameter_index,
                            "smarts":m.smarts,"atomIndices":m.atoms,
                            "heights":m.peaks.iter().map(|p|p.height).collect::<Vec<_>>(),
                            "positions":m.peaks.iter().map(|p|p.position).collect::<Vec<_>>(),
                            "widths":m.peaks.iter().map(|p|p.width).collect::<Vec<_>>()
                        })
                    })
                    .collect();
                assert_eq!(json!(actual), mode["matches"], "{smiles}");
            }
        }
    }

    #[test]
    fn malformed_tables_fail_closed() {
        for data in [
            "[C:1]\t1\t0\n",
            "[C:1]\t1\t0\t0.1\n",
            "bad\twrong\t0\t1\n",
            "[C:1][C:2][C:3][C:4]\tNaN\t0\t1\n",
            "[C:1][C:2][C:3][C:4]\t1\t0\t0\n",
        ] {
            assert!(parse_table(data).is_err());
        }
        for (data, reason) in [
            ("[C:1][C:2][C:2][C:4]\t1\t0\t1\n", "duplicate atom map"),
            ("[C:1][C:2][C:3][C:4]\t1\tx\t1\n", "invalid coefficient"),
            (
                "[C:1][C:2][C:3][C:4]\t1,2\t0\t1\n",
                "unequal coefficient counts",
            ),
        ] {
            let error = parse_table(data).err().expect(reason).to_string();
            assert!(error.contains(reason), "{error}");
            assert!(error.starts_with("Gaussian torsion pattern error: line 1"));
        }
        let molecule = chematic_smiles::parse("CCCC").unwrap();
        let view = chematic_smiles::rdkit_mol_view(&molecule).unwrap();
        let mut short = vec![false; view.num_bonds() + 1];
        assert!(match_v4_experimental_torsions_with_done(&view, true, true, &mut short).is_err());
    }
}
