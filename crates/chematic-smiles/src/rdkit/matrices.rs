//! `MolOps::getDistanceMat` and `MolOps::get3DDistanceMat` (RDKit
//! 2026.03.1 `Matrices.cpp`).

mod checked_3d;
pub use checked_3d::rdkit_distance_matrix_3d_checked;

use super::{RdkitSmilesError, mol::Mol};
use chematic_core::Molecule;

/// `LOCAL_INF`: the distance of atoms in different fragments.
const LOCAL_INF: f64 = 1e8;

// Bound both input preparation and quadratic storage. The topological path
// holds three flat f64 buffers during Floyd-Warshall (24 MiB at this cap).
const MAX_MATRIX_ENTRIES: usize = 1024 * 1024;

pub(super) fn checked_len(n: usize) -> Result<usize, RdkitSmilesError> {
    let entries = n.checked_mul(n).ok_or_else(|| {
        RdkitSmilesError::Unsupported(format!("distance matrix dimensions overflow for {n} atoms"))
    })?;
    if entries > MAX_MATRIX_ENTRIES {
        return Err(RdkitSmilesError::Unsupported(format!(
            "distance matrix resource limit: {n} atoms require {entries} entries; maximum is {MAX_MATRIX_ENTRIES} entries (1024 atoms)"
        )));
    }
    Ok(entries)
}

pub(super) fn filled(len: usize, value: f64) -> Result<Vec<f64>, RdkitSmilesError> {
    let mut values = Vec::new();
    values.try_reserve_exact(len).map_err(|err| {
        RdkitSmilesError::Unsupported(format!("distance matrix allocation failed: {err}"))
    })?;
    values.resize(len, value);
    Ok(values)
}

pub(super) fn into_rows(flat: Vec<f64>, n: usize) -> Result<Vec<Vec<f64>>, RdkitSmilesError> {
    let mut rows = Vec::new();
    rows.try_reserve_exact(n).map_err(|err| {
        RdkitSmilesError::Unsupported(format!("distance matrix row allocation failed: {err}"))
    })?;
    for chunk in flat.chunks(n.max(1)).take(n) {
        let mut row = filled(chunk.len(), 0.0)?;
        row.copy_from_slice(chunk);
        rows.push(row);
    }
    Ok(rows)
}

/// `getDistanceMat(mol, useBO, useAtomWts)`: Floyd-Warshall over bond
/// weights 1 (`useBO`: `1 / order`, aromatic bonds `2/3`), then with
/// `useAtomWts` the diagonal set to `6 / atomic number`.
pub(crate) fn distance_mat(
    mol: &Mol,
    use_bo: bool,
    use_atom_wts: bool,
) -> Result<Vec<f64>, RdkitSmilesError> {
    let n = mol.atoms.len();
    let mut d = filled(checked_len(n)?, LOCAL_INF)?;
    for i in 0..n {
        d[i * n + i] = 0.0;
    }
    for bond in &mol.bonds {
        let contrib = if !use_bo {
            1.0
        } else if bond.aromatic {
            2.0 / 3.0
        } else {
            1.0 / bond.bt.as_double()
        };
        d[bond.begin * n + bond.end] = contrib;
        d[bond.end * n + bond.begin] = contrib;
    }
    if mol.bonds.iter().any(|bond| {
        bond.begin == bond.end || (use_bo && (bond.aromatic || bond.bt.as_double() != 1.0))
    }) {
        floyd_warshall(n, &mut d)?;
    } else {
        unweighted_distances(mol, &mut d);
    }
    if use_atom_wts {
        for i in 0..n {
            d[i * n + i] = 6.0 / f64::from(mol.atoms[i].anum);
        }
    }
    Ok(d)
}

/// Breadth-first traversal computes exact integral distances on unweighted bonds.
fn unweighted_distances(mol: &Mol, distances: &mut [f64]) {
    let n = mol.atoms.len();
    let mut neighbors = vec![Vec::new(); n];
    for bond in &mol.bonds {
        neighbors[bond.begin].push(bond.end);
        neighbors[bond.end].push(bond.begin);
    }
    let mut queue = Vec::with_capacity(n);
    for start in 0..n {
        let row = &mut distances[start * n..(start + 1) * n];
        // Reset direct edges so that the first discovery determines each distance.
        row.fill(LOCAL_INF);
        row[start] = 0.0;
        queue.clear();
        queue.push(start);
        let mut cursor = 0;
        while cursor < queue.len() {
            let current = queue[cursor];
            cursor += 1;
            let next_distance = row[current] + 1.0;
            for &next in &neighbors[current] {
                if row[next] == LOCAL_INF {
                    row[next] = next_distance;
                    queue.push(next);
                }
            }
        }
    }
}

/// RDKit's `FloydWarshall` (`v1 <= v2` keeps the old distance).
fn floyd_warshall(n: usize, d: &mut [f64]) -> Result<(), RdkitSmilesError> {
    // With zero diagonal and positive edges, row k and column k stay fixed
    // during iteration k, so in-place updates use exactly the same operands.
    if (0..n).all(|i| d[i * n + i] == 0.0) {
        let mut via = filled(n, 0.0)?;
        for k in 0..n {
            via.copy_from_slice(&d[k * n..(k + 1) * n]);
            for row in d.chunks_exact_mut(n) {
                let dik = row[k];
                if dik == LOCAL_INF {
                    continue;
                }
                for (value, &step) in row.iter_mut().zip(&via) {
                    *value = value.min(dik + step);
                }
            }
        }
        return Ok(());
    }
    let mut last = filled(d.len(), 0.0)?;
    last.copy_from_slice(d);
    let mut curr = filled(d.len(), 0.0)?;
    for k in 0..n {
        let via = &last[k * n..(k + 1) * n];
        for (previous, output) in last.chunks_exact(n).zip(curr.chunks_exact_mut(n)) {
            let dik = previous[k];
            if dik == LOCAL_INF {
                output.copy_from_slice(previous);
                continue;
            }
            for ((&old, &step), value) in previous.iter().zip(via).zip(output.iter_mut()) {
                *value = old.min(dik + step);
            }
        }
        std::mem::swap(&mut curr, &mut last);
    }
    d.copy_from_slice(&last);
    Ok(())
}

/// `get3DDistanceMat(mol, confId, useAtomWts)` for the conformer `coords`.
pub(crate) fn distance_mat_3d(
    mol: &Mol,
    coords: &[[f64; 3]],
    use_atom_wts: bool,
) -> Result<Vec<f64>, RdkitSmilesError> {
    let n = mol.atoms.len();
    let mut d = filled(checked_len(n)?, 0.0)?;
    for i in 0..n {
        d[i * n + i] = if use_atom_wts {
            6.0 / f64::from(mol.atoms[i].anum)
        } else {
            0.0
        };
        for j in i + 1..n {
            let (p, q) = (coords[i], coords[j]);
            let (dx, dy, dz) = (p[0] - q[0], p[1] - q[1], p[2] - q[2]);
            let dist = (dx * dx + dy * dy + dz * dz).sqrt();
            d[i * n + j] = dist;
            d[j * n + i] = dist;
        }
    }
    Ok(d)
}

/// `Chem.GetDistanceMatrix(m, useBO, useAtomWts)` for
/// `m = Chem.MolFromSmiles(s)` (RDKit 2026.03.1; the `Chem.AddHs` molecule
/// when `mol` carries added hydrogens): topological distances by
/// Floyd-Warshall, `1e8` between fragments; `use_bo` weights bonds by
/// `1 / bond order` (aromatic `2/3`), `use_atom_wts` sets the diagonal to
/// `6 / atomic number`. One row per atom in RDKit's atom order.
///
/// Inputs and prepared models are limited to 1024 atoms (1,048,576 entries).
/// The input check precedes RDKit-model preparation, including H removal.
/// Size/overflow/allocation errors return [`RdkitSmilesError::Unsupported`]
/// rather than attempting an unbounded dense allocation (RDKit #9647).
pub fn rdkit_distance_matrix(
    mol: &Molecule,
    use_bo: bool,
    use_atom_wts: bool,
) -> Result<Vec<Vec<f64>>, RdkitSmilesError> {
    let (d, n) = rdkit_distance_matrix_flat(mol, use_bo, use_atom_wts)?;
    into_rows(d, n)
}

/// Flat topological distances and the matrix dimension.
pub fn rdkit_distance_matrix_flat(
    mol: &Molecule,
    use_bo: bool,
    use_atom_wts: bool,
) -> Result<(Vec<f64>, usize), RdkitSmilesError> {
    checked_len(mol.atom_count())?;
    let cached = super::rdkit_mol_for_graph(mol);
    let m = cached.as_ref().as_ref().map_err(Clone::clone)?;
    let n = m.atoms.len();
    Ok((distance_mat(m, use_bo, use_atom_wts)?, n))
}

/// `Chem.Get3DDistanceMatrix(m, useAtomWts=...)` for RDKit's molecule of
/// `mol` (as in [`rdkit_distance_matrix`]) with the conformer `coords`
/// (one `[x, y, z]` per atom in RDKit's atom order).
/// The same 1024-input/prepared-atom cap and fallible-allocation policy as
/// [`rdkit_distance_matrix`] apply, before model preparation.
pub fn rdkit_distance_matrix_3d(
    mol: &Molecule,
    coords: &[[f64; 3]],
    use_atom_wts: bool,
) -> Result<Vec<Vec<f64>>, RdkitSmilesError> {
    checked_len(mol.atom_count())?;
    let m = super::rdkit_mol_for_writing(mol)?;
    let n = m.atoms.len();
    if coords.len() != n {
        return Err(RdkitSmilesError::Unsupported(format!(
            "{} coordinates for {n} atoms",
            coords.len()
        )));
    }
    let d = distance_mat_3d(&m, coords, use_atom_wts)?;
    into_rows(d, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked_dimensions_cover_the_rdkit_9647_boundary_without_allocating() {
        assert_eq!(checked_len(0).unwrap(), 0);
        assert_eq!(checked_len(1024).unwrap(), MAX_MATRIX_ENTRIES);
        for n in [1025, 46_341, 65_535, 65_536, 65_537] {
            assert!(
                checked_len(n)
                    .unwrap_err()
                    .to_string()
                    .contains("resource limit")
            );
        }
        assert!(
            checked_len(usize::MAX)
                .unwrap_err()
                .to_string()
                .contains("overflow")
        );
    }

    #[test]
    fn optimized_floyd_matches_original_order() {
        for n in [1, 2, 7, 31] {
            let mut original: Vec<f64> = (0..n * n)
                .map(|i| {
                    if i / n == i % n {
                        0.0
                    } else if (i * 19) % 11 < 3 {
                        (i % 5 + 1) as f64 / 3.0
                    } else {
                        LOCAL_INF
                    }
                })
                .collect();
            let mut optimized = original.clone();
            let mut current = vec![0.0; n * n];
            for k in 0..n {
                for i in 0..n {
                    for j in 0..n {
                        let a = original[i * n + j];
                        let b = original[i * n + k] + original[k * n + j];
                        current[i * n + j] = if a <= b { a } else { b };
                    }
                }
                std::mem::swap(&mut original, &mut current);
            }
            floyd_warshall(n, &mut optimized).unwrap();
            assert_eq!(optimized, original);
        }
    }

    #[test]
    fn floyd_preserves_nonzero_diagonal_semantics() {
        let mut actual = vec![1.0, 1.0, 1.0, 0.0];
        let mut expected = actual.clone();
        let mut next = vec![0.0; 4];
        for k in 0..2 {
            for i in 0..2 {
                for j in 0..2 {
                    let old = expected[i * 2 + j];
                    let candidate = expected[i * 2 + k] + expected[k * 2 + j];
                    next[i * 2 + j] = if old <= candidate { old } else { candidate };
                }
            }
            std::mem::swap(&mut expected, &mut next);
        }
        floyd_warshall(2, &mut actual).unwrap();
        assert_eq!(actual, expected);
    }

    #[test]
    fn graph_model_cache_is_shared_and_invalidated_by_edit() {
        let mut mol = crate::parse("CCO").unwrap();
        let first = super::super::rdkit_mol_for_graph(&mol);
        let same = super::super::rdkit_mol_for_graph(&mol);
        assert!(std::sync::Arc::ptr_eq(&first, &same));
        let cloned = mol.clone();
        let separate = super::super::rdkit_mol_for_graph(&cloned);
        assert!(!std::sync::Arc::ptr_eq(&first, &separate));
        let last = mol.atoms().last().unwrap().0;
        mol.remove_atom(last);
        let changed = super::super::rdkit_mol_for_graph(&mol);
        assert!(!std::sync::Arc::ptr_eq(&first, &changed));
        assert_eq!(changed.as_ref().as_ref().unwrap().atoms.len(), 2);
    }

    #[test]
    fn graph_preparation_matches_stereo_preparation_for_matrices() {
        for smiles in [
            "C[C@H](O)Cl",
            "F/C=C/F",
            "c1ccccc1",
            "C[N+](C)(C)C",
            "[H]C([H])([H])[H]",
            "C.C",
        ] {
            let mol = crate::parse(smiles).unwrap();
            let original = super::super::rdkit_mol_for_writing(&mol).unwrap();
            let cached = super::super::rdkit_mol_for_graph(&mol);
            let graph = cached.as_ref().as_ref().unwrap();
            for weighted in [false, true] {
                for atom_weights in [false, true] {
                    assert_eq!(
                        distance_mat(&original, weighted, atom_weights).unwrap(),
                        distance_mat(&graph, weighted, atom_weights).unwrap(),
                        "{smiles}"
                    );
                }
            }
        }
    }

    #[test]
    fn breadth_first_matches_floyd_warshall() {
        for smiles in ["C", "CC(C)O", "c1ccccc1", "C1CCC2CCCCC2C1", "CC.O", "N#N"] {
            let molecule = crate::parse(smiles).unwrap();
            let model = super::super::rdkit_mol_for_writing(&molecule).unwrap();
            let n = model.atoms.len();
            let actual = distance_mat(&model, false, false).unwrap();
            let mut reference = vec![LOCAL_INF; n * n];
            for i in 0..n {
                reference[i * n + i] = 0.0;
            }
            for bond in &model.bonds {
                reference[bond.begin * n + bond.end] = 1.0;
                reference[bond.end * n + bond.begin] = 1.0;
            }
            floyd_warshall(n, &mut reference).unwrap();
            assert_eq!(actual, reference, "{smiles}");
        }
    }

    #[test]
    fn nested_rows_handle_empty_and_small_matrices() {
        assert!(into_rows(Vec::new(), 0).unwrap().is_empty());
        assert_eq!(
            into_rows(vec![0., 1., 1., 0.], 2).unwrap(),
            [[0., 1.], [1., 0.]]
        );
    }
}
