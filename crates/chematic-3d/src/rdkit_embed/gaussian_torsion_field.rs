//! Aggregation of Gaussian torsion terms for a molecular coordinate set.
//!
//! This covers only Gaussian torsion contributions, not distance bounds,
//! improper or angle terms, minimization, or full ETKDGv4 embedding.

use std::{collections::HashMap, sync::Arc};

use super::gaussian_torsion::{
    GaussianPeak, GaussianTorsionError, GaussianTorsionProfile, GaussianTorsionTable,
};
use super::gaussian_torsion_patterns::GaussianTorsionMatch;

/// A Gaussian torsion term, with zero-based molecular atom indices.
#[derive(Clone, Debug)]
pub struct GaussianTorsionTerm {
    pub atoms: [usize; 4],
    pub peaks: Vec<GaussianPeak>,
    /// Scaling applied to both the energy and its Cartesian gradient.
    pub scale: f64,
}

/// Invalid molecular torsion terms or coordinates.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum GaussianTorsionFieldError {
    AtomOutOfRange {
        term: usize,
        atom: usize,
        atom_count: usize,
    },
    RepeatedAtom {
        term: usize,
    },
    InvalidScale {
        term: usize,
    },
    InvalidSharedScale,
    InvalidProfile {
        term: usize,
        source: GaussianTorsionError,
    },
    CoordinateCount {
        expected: usize,
        actual: usize,
    },
    NonFiniteCoordinates {
        atom: usize,
    },
    InvalidGeometry {
        term: usize,
        source: GaussianTorsionError,
    },
    NonFiniteSum,
}

impl std::fmt::Display for GaussianTorsionFieldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AtomOutOfRange {
                term,
                atom,
                atom_count,
            } => write!(f, "torsion {term}: atom {atom} outside {atom_count} atoms"),
            Self::RepeatedAtom { term } => write!(f, "torsion {term}: repeated atom"),
            Self::InvalidScale { term } => write!(f, "torsion {term}: scale must be finite"),
            Self::InvalidSharedScale => f.write_str("shared torsion scale must be finite"),
            Self::InvalidProfile { term, source } => write!(f, "torsion {term}: {source}"),
            Self::CoordinateCount { expected, actual } => {
                write!(f, "expected {expected} coordinates, got {actual}")
            }
            Self::NonFiniteCoordinates { atom } => {
                write!(f, "atom {atom}: coordinates must be finite")
            }
            Self::InvalidGeometry { term, source } => write!(f, "torsion {term}: {source}"),
            Self::NonFiniteSum => f.write_str("Gaussian torsion aggregate is not finite"),
        }
    }
}
impl std::error::Error for GaussianTorsionFieldError {}

/// Aggregate energy and energy gradient in molecular atom order.
#[derive(Clone, Debug, PartialEq)]
pub struct GaussianTorsionFieldValue {
    pub energy: f64,
    /// Physical forces are the negatives of these derivatives.
    pub gradient: Vec<[f64; 3]>,
}

struct PreparedTerm {
    atoms: [usize; 4],
    table: Arc<GaussianTorsionTable>,
    scale: f64,
}

/// Prepared collection of Gaussian torsion terms.
///
/// Shared profiles reuse one immutable lookup table. Term order is preserved;
/// no basic-knowledge, distance, or molecular force-field terms are added.
pub struct GaussianTorsionField {
    atom_count: usize,
    terms: Vec<PreparedTerm>,
}

impl GaussianTorsionField {
    pub fn new(
        atom_count: usize,
        terms: Vec<GaussianTorsionTerm>,
    ) -> Result<Self, GaussianTorsionFieldError> {
        let mut cache: HashMap<Vec<[u64; 3]>, Arc<GaussianTorsionTable>> = HashMap::new();
        let mut prepared = Vec::with_capacity(terms.len());
        for (index, term) in terms.into_iter().enumerate() {
            for (position, &atom) in term.atoms.iter().enumerate() {
                if atom >= atom_count {
                    return Err(GaussianTorsionFieldError::AtomOutOfRange {
                        term: index,
                        atom,
                        atom_count,
                    });
                }
                if term.atoms[..position].contains(&atom) {
                    return Err(GaussianTorsionFieldError::RepeatedAtom { term: index });
                }
            }
            if !term.scale.is_finite() {
                return Err(GaussianTorsionFieldError::InvalidScale { term: index });
            }
            let key: Vec<_> = term
                .peaks
                .iter()
                .map(|p| [p.height.to_bits(), p.position.to_bits(), p.width.to_bits()])
                .collect();
            let table = if let Some(table) = cache.get(&key) {
                Arc::clone(table)
            } else {
                let profile = GaussianTorsionProfile::new(term.peaks).map_err(|source| {
                    GaussianTorsionFieldError::InvalidProfile {
                        term: index,
                        source,
                    }
                })?;
                let table = Arc::new(profile.lookup_table().map_err(|source| {
                    GaussianTorsionFieldError::InvalidProfile {
                        term: index,
                        source,
                    }
                })?);
                cache.insert(key, Arc::clone(&table));
                table
            };
            prepared.push(PreparedTerm {
                atoms: term.atoms,
                table,
                scale: term.scale,
            });
        }
        Ok(Self {
            atom_count,
            terms: prepared,
        })
    }

    /// Prepare the experimental matches from `match_v4_experimental_torsions`.
    /// This does not add basic-knowledge or force-field terms.
    pub fn from_matches(
        atom_count: usize,
        matches: &[GaussianTorsionMatch],
        scale: f64,
    ) -> Result<Self, GaussianTorsionFieldError> {
        if !scale.is_finite() {
            return Err(GaussianTorsionFieldError::InvalidSharedScale);
        }
        Self::new(
            atom_count,
            matches
                .iter()
                .map(|m| GaussianTorsionTerm {
                    atoms: m.atoms,
                    peaks: m.peaks.clone(),
                    scale,
                })
                .collect(),
        )
    }

    /// Evaluate all terms in order. Errors leave no partially accumulated output.
    /// The independently interpolated derivative is not exactly the derivative
    /// of the piecewise-linear interpolated energy; see `GaussianTorsionTable`.
    pub fn evaluate(
        &self,
        coordinates: &[[f64; 3]],
    ) -> Result<GaussianTorsionFieldValue, GaussianTorsionFieldError> {
        if coordinates.len() != self.atom_count {
            return Err(GaussianTorsionFieldError::CoordinateCount {
                expected: self.atom_count,
                actual: coordinates.len(),
            });
        }
        for (atom, point) in coordinates.iter().enumerate() {
            if !point.iter().all(|x| x.is_finite()) {
                return Err(GaussianTorsionFieldError::NonFiniteCoordinates { atom });
            }
        }
        let mut energy = 0.0;
        let mut gradient = vec![[0.0; 3]; self.atom_count];
        for (index, term) in self.terms.iter().enumerate() {
            let points = term.atoms.map(|atom| coordinates[atom]);
            let value = term.table.evaluate_cartesian(points).map_err(|source| {
                GaussianTorsionFieldError::InvalidGeometry {
                    term: index,
                    source,
                }
            })?;
            energy += term.scale * value.energy;
            for (local, &atom) in term.atoms.iter().enumerate() {
                for axis in 0..3 {
                    gradient[atom][axis] += term.scale * value.gradient[local][axis];
                }
            }
        }
        if !energy.is_finite() || !gradient.iter().flatten().all(|x| x.is_finite()) {
            return Err(GaussianTorsionFieldError::NonFiniteSum);
        }
        Ok(GaussianTorsionFieldValue { energy, gradient })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rdkit_embed::gaussian_torsion_patterns::match_v4_experimental_torsions;
    use serde_json::Value;

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-9 * (1.0 + expected.abs()),
            "actual {actual}, expected {expected}"
        );
    }

    #[test]
    fn molecular_torsion_fields_match_rdkit_wheel() {
        let fixture: Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion-field/rdkit-2026.09.3-macos-arm64.json"
        ))
        .unwrap();
        let rows = fixture["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 64);
        let (mut max_energy_delta, mut max_gradient_delta) = (0.0_f64, 0.0_f64);
        let mut comparisons = 0;
        for row in rows {
            let smiles = row["smiles"].as_str().unwrap();
            let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
            let matches = match_v4_experimental_torsions(&view, true, true).unwrap();
            let expected_terms = row["terms"].as_array().unwrap();
            assert_eq!(matches.len(), expected_terms.len(), "{smiles}");
            for (actual, expected) in matches.iter().zip(expected_terms) {
                assert_eq!(
                    actual.bond_index as u64,
                    expected["bondIndex"].as_u64().unwrap()
                );
                assert_eq!(
                    actual.parameter_index as u64,
                    expected["torsionIndex"].as_u64().unwrap()
                );
                assert_eq!(actual.smarts, expected["smarts"].as_str().unwrap());
                for i in 0..4 {
                    assert_eq!(
                        actual.atoms[i] as u64,
                        expected["atomIndices"][i].as_u64().unwrap()
                    );
                }
                assert_eq!(
                    actual.peaks.len(),
                    expected["heights"].as_array().unwrap().len()
                );
                for (i, peak) in actual.peaks.iter().enumerate() {
                    close(peak.height, expected["heights"][i].as_f64().unwrap());
                    close(peak.position, expected["positions"][i].as_f64().unwrap());
                    close(peak.width, expected["widths"][i].as_f64().unwrap());
                }
            }
            let coords: Vec<[f64; 3]> = row["coordinates"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| std::array::from_fn(|i| p[i].as_f64().unwrap()))
                .collect();
            for outcome in row["outcomes"].as_array().unwrap() {
                let scale = outcome["scale"].as_f64().unwrap();
                let field =
                    GaussianTorsionField::from_matches(coords.len(), &matches, scale).unwrap();
                let value = field.evaluate(&coords).unwrap();
                if comparisons == 0 {
                    let reflected: Vec<_> = coords.iter().map(|p| [-p[0], p[1], p[2]]).collect();
                    let mirror = field.evaluate(&reflected).unwrap();
                    close(value.energy, mirror.energy);
                    for (a, b) in value.gradient.iter().zip(&mirror.gradient) {
                        close(-a[0], b[0]);
                        close(a[1], b[1]);
                        close(a[2], b[2]);
                    }
                }
                let expected_energy = outcome["energy"].as_f64().unwrap();
                close(value.energy, expected_energy);
                max_energy_delta = max_energy_delta.max((value.energy - expected_energy).abs());
                for (atom, gradient) in value.gradient.iter().enumerate() {
                    for (axis, actual) in gradient.iter().enumerate() {
                        let expected = outcome["gradient"][atom][axis].as_f64().unwrap();
                        close(*actual, expected);
                        max_gradient_delta = max_gradient_delta.max((actual - expected).abs());
                    }
                }
                comparisons += 1;
            }
        }
        assert_eq!(comparisons, 128);
        println!(
            "max energy delta: {max_energy_delta:e}; max gradient delta: {max_gradient_delta:e}"
        );
    }

    fn peak() -> GaussianPeak {
        GaussianPeak {
            height: 1.0,
            position: 0.0,
            width: 1.0,
        }
    }
    fn term(atoms: [usize; 4]) -> GaussianTorsionTerm {
        GaussianTorsionTerm {
            atoms,
            peaks: vec![peak()],
            scale: 1.0,
        }
    }

    #[test]
    fn shared_profiles_are_cached_and_invalid_inputs_fail_without_partial_output() {
        let field =
            GaussianTorsionField::new(5, vec![term([0, 1, 2, 3]), term([1, 2, 3, 4])]).unwrap();
        assert!(Arc::ptr_eq(&field.terms[0].table, &field.terms[1].table));
        assert!(matches!(
            GaussianTorsionField::new(4, vec![term([0, 1, 2, 4])]),
            Err(GaussianTorsionFieldError::AtomOutOfRange { .. })
        ));
        assert!(matches!(
            GaussianTorsionField::new(4, vec![term([0, 1, 2, 2])]),
            Err(GaussianTorsionFieldError::RepeatedAtom { .. })
        ));
        let mut invalid = term([0, 1, 2, 3]);
        invalid.scale = f64::NAN;
        assert!(matches!(
            GaussianTorsionField::new(4, vec![invalid]),
            Err(GaussianTorsionFieldError::InvalidScale { .. })
        ));
        let mut invalid = term([0, 1, 2, 3]);
        invalid.peaks[0].width = 0.0;
        assert!(matches!(
            GaussianTorsionField::new(4, vec![invalid]),
            Err(GaussianTorsionFieldError::InvalidProfile { .. })
        ));
        assert!(matches!(
            field.evaluate(&[[0.0; 3]; 4]),
            Err(GaussianTorsionFieldError::CoordinateCount { .. })
        ));
        assert!(matches!(
            field.evaluate(&[[0.0; 3]; 5]),
            Err(GaussianTorsionFieldError::InvalidGeometry { .. })
        ));
        let mut invalid = [[0.0; 3]; 5];
        invalid[4][1] = f64::NAN;
        assert!(matches!(
            field.evaluate(&invalid),
            Err(GaussianTorsionFieldError::NonFiniteCoordinates { atom: 4 })
        ));
        let mut huge = term([0, 1, 2, 3]);
        huge.scale = f64::MAX;
        let huge_field = GaussianTorsionField::new(4, vec![huge]).unwrap();
        assert!(matches!(
            huge_field.evaluate(&[
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 1.0, 1.0],
            ]),
            Err(GaussianTorsionFieldError::NonFiniteSum)
        ));
        let empty = GaussianTorsionField::new(2, vec![])
            .unwrap()
            .evaluate(&[[0.0; 3]; 2])
            .unwrap();
        assert_eq!(empty.energy, 0.0);
        assert_eq!(empty.gradient, vec![[0.0; 3]; 2]);
        assert!(matches!(
            GaussianTorsionField::from_matches(0, &[], f64::NAN),
            Err(GaussianTorsionFieldError::InvalidSharedScale)
        ));
    }
}
