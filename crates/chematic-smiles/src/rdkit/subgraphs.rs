//! RDKit Release_2026_09_3 `Subgraphs.cpp` / `SubgraphUtils.cpp`
//! (`FindAllSubgraphsOfLengthN`, `FindUniqueSubgraphsOfLengthN`) and
//! `Chem.CanonicalRankAtoms` on the sanitized RDKit model.
//! Upstream copyright (C) 2003-2026 Greg Landrum and other RDKit contributors.
//! BSD-3-Clause; see THIRD_PARTY_NOTICES.md.

use std::collections::BTreeMap;

use chematic_core::Molecule;

use super::{RdkitSmilesError, graph_queries, mol::Mol, periodic};

/// Options of [`rdkit_subgraphs_of_length`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct RdkitSubgraphParams {
    /// `useHs`: include bonds to graph hydrogen atoms.
    pub use_hs: bool,
    /// `rootedAtAtom`: only subgraphs whose first bond touches this atom.
    pub rooted_at_atom: Option<usize>,
}

/// Bound on the number of subgraphs returned (the enumeration is
/// exponential); exceeding it is an error rather than a truncated result.
pub const RDKIT_SUBGRAPH_RESULT_LIMIT: usize = 1_000_000;

fn unsupported(detail: impl Into<String>) -> RdkitSmilesError {
    RdkitSmilesError::Unsupported(detail.into())
}

/// `getNbrsList`: per bond (ordered map), its neighbouring bonds in atom
/// bond order.
fn nbrs_list(model: &Mol, use_hs: bool) -> BTreeMap<usize, Vec<usize>> {
    let mut nbrs: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, atom) in model.atoms.iter().enumerate() {
        if !(use_hs || atom.anum != 1) {
            continue;
        }
        for &b1 in &model.atom_bonds[i] {
            let other = model.bonds[b1].other(i);
            if !(use_hs || model.atoms[other].anum != 1) {
                continue;
            }
            let entry = nbrs.entry(b1).or_default();
            for &b2 in &model.atom_bonds[i] {
                let o2 = model.bonds[b2].other(i);
                if b1 != b2 && (use_hs || model.atoms[o2].anum != 1) {
                    entry.push(b2);
                }
            }
        }
    }
    nbrs
}

fn recurse_walk(
    nbrs: &BTreeMap<usize, Vec<usize>>,
    spath: Vec<usize>,
    mut cands: Vec<usize>,
    target: usize,
    mut forbidden: Vec<bool>,
    res: &mut Vec<Vec<usize>>,
) -> Result<(), RdkitSmilesError> {
    if spath.len() == target {
        if res.len() >= RDKIT_SUBGRAPH_RESULT_LIMIT {
            return Err(unsupported(
                "subgraph enumeration exceeds 1,000,000 results",
            ));
        }
        res.push(spath);
        return Ok(());
    }
    if spath.len() > target {
        return Ok(());
    }
    while let Some(next) = cands.pop() {
        if !forbidden[next] {
            forbidden[next] = true;
            let mut tstack = cands.clone();
            if let Some(nb) = nbrs.get(&next) {
                tstack.extend(nb.iter().copied().filter(|&b| !forbidden[b]));
            }
            let mut tpath = spath.clone();
            tpath.push(next);
            recurse_walk(nbrs, tpath, tstack, target, forbidden.clone(), res)?;
        }
    }
    Ok(())
}

fn all_subgraphs(
    model: &Mol,
    length: usize,
    params: &RdkitSubgraphParams,
) -> Result<Vec<Vec<usize>>, RdkitSmilesError> {
    let mut res = Vec::new();
    if length == 0 {
        return Ok(res);
    }
    let nbrs = nbrs_list(model, params.use_hs);
    let mut forbidden = vec![false; model.bonds.len()];
    for (&i, cands) in &nbrs {
        if forbidden[i] {
            continue;
        }
        if let Some(root) = params.rooted_at_atom {
            let b = &model.bonds[i];
            if b.begin != root && b.end != root {
                continue;
            }
        }
        forbidden[i] = true;
        recurse_walk(
            &nbrs,
            vec![i],
            cands.clone(),
            length,
            forbidden.clone(),
            &mut res,
        )?;
    }
    Ok(res)
}

/// `Chem.FindAllSubgraphsOfLengthN(mol, length, useHs, rootedAtAtom)`:
/// every connected (possibly branched) set of `length` bonds, as bond
/// indices of the sanitized RDKit model, in RDKit's order.
pub fn rdkit_subgraphs_of_length(
    mol: &Molecule,
    length: usize,
    params: &RdkitSubgraphParams,
) -> Result<Vec<Vec<usize>>, RdkitSmilesError> {
    let model = graph_queries::prepare(mol)?;
    all_subgraphs(&model, length, params)
}

fn hash_combine(seed: u32, value: u32) -> u32 {
    seed ^ value
        .wrapping_add(0x9e37_79b9)
        .wrapping_add(seed << 6)
        .wrapping_add(seed >> 2)
}

fn hash_vec(values: &[u32]) -> u32 {
    values.iter().fold(0u32, |s, &v| hash_combine(s, v))
}

fn atom_mass(model: &Mol, i: usize) -> f64 {
    let a = &model.atoms[i];
    if a.isotope != 0 {
        chematic_core::Element::from_atomic_number(a.anum as u8).map_or(f64::from(a.isotope), |e| {
            chematic_core::atomic_weight::rdkit_isotope_mass(e, a.isotope as u16)
        })
    } else {
        periodic::atomic_weight(a.anum)
    }
}

/// `calcPathDiscriminators(mol, path, useBO)`.
fn path_discriminators(model: &Mol, path: &[usize], use_bo: bool) -> (u32, usize, usize) {
    let mut used: Vec<i64> = vec![-1; model.atoms.len()];
    let mut atoms: Vec<usize> = Vec::new();
    let mut degrees: Vec<u32> = Vec::new();
    for &bi in path {
        let b = &model.bonds[bi];
        for a in [b.begin, b.end] {
            if used[a] < 0 {
                used[a] = atoms.len() as i64;
                atoms.push(a);
                degrees.push(1);
            } else {
                degrees[used[a] as usize] += 1;
            }
        }
    }
    let mut invars: Vec<u32> = atoms
        .iter()
        .zip(&degrees)
        .map(|(&i, &deg)| {
            let a = &model.atoms[i];
            let mut invar = a.anum;
            invar = hash_combine(invar, deg);
            invar = hash_combine(invar, a.charge as u32);
            let delta = (atom_mass(model, i) - periodic::atomic_weight(a.anum)) as i32;
            invar = hash_combine(invar, delta as u32);
            if a.aromatic {
                invar = hash_combine(invar, 1);
            }
            invar
        })
        .collect();
    let n = atoms.len();
    for _ in 0..(path.len() / 2 + 1) {
        let mut loc: Vec<Vec<u32>> = vec![Vec::new(); n];
        for &bi in path {
            let b = &model.bonds[bi];
            let (ib, ie) = (used[b.begin] as usize, used[b.end] as usize);
            let (mut v1, mut v2) = (invars[ib], invars[ie]);
            if use_bo {
                let bt = if b.aromatic { 12 } else { b.bt as u32 };
                v1 = hash_combine(v1, bt);
                v2 = hash_combine(v2, bt);
            }
            loc[ib].push(v2);
            loc[ie].push(v1);
        }
        for (i, l) in loc.iter_mut().enumerate() {
            l.sort_unstable();
            invars[i] = hash_vec(l);
        }
    }
    invars.sort_unstable();
    (hash_vec(&invars), path.len(), n)
}

/// `Chem.FindUniqueSubgraphsOfLengthN(mol, length, useHs, useBO,
/// rootedAtAtom)`: [`rdkit_subgraphs_of_length`] keeping the first subgraph
/// of each topological class (RDKit's path discriminators).
pub fn rdkit_unique_subgraphs_of_length(
    mol: &Molecule,
    length: usize,
    use_bo: bool,
    params: &RdkitSubgraphParams,
) -> Result<Vec<Vec<usize>>, RdkitSmilesError> {
    let model = graph_queries::prepare(mol)?;
    let all = all_subgraphs(&model, length, params)?;
    let mut seen: Vec<(u32, usize, usize)> = Vec::new();
    let mut res = Vec::new();
    for p in all {
        let d = path_discriminators(&model, &p, use_bo);
        if !seen.contains(&d) {
            seen.push(d);
            res.push(p);
        }
    }
    Ok(res)
}

/// Options of [`rdkit_canonical_rank_atoms`] (RDKit defaults).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct RdkitRankParams {
    /// `breakTies`: `false` gives symmetry classes (equal ranks for
    /// equivalent atoms).
    pub break_ties: bool,
    /// `includeChirality`.
    pub include_chirality: bool,
    /// `includeIsotopes`.
    pub include_isotopes: bool,
}

impl Default for RdkitRankParams {
    fn default() -> Self {
        Self {
            break_ties: true,
            include_chirality: true,
            include_isotopes: true,
        }
    }
}

/// `Chem.CanonicalRankAtoms(mol, breakTies, includeChirality,
/// includeIsotopes)` on the sanitized RDKit model.
pub fn rdkit_canonical_rank_atoms(
    mol: &Molecule,
    params: &RdkitRankParams,
) -> Result<Vec<u32>, RdkitSmilesError> {
    let model = graph_queries::prepare(mol)?;
    Ok(super::rank::rank_mol_atoms_with_options(
        &model,
        params.include_chirality,
        params.include_isotopes,
        params.break_ties,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(s: &str) -> Molecule {
        crate::parse(s).unwrap()
    }

    #[test]
    fn branched_subgraphs_rdkit_example() {
        // RDKit 2026.09.3: FindAllSubgraphsOfLengthN / FindUniqueSubgraphsOfLengthN.
        let m = p("CCC(C)C");
        let got = rdkit_subgraphs_of_length(&m, 3, &RdkitSubgraphParams::default()).unwrap();
        assert_eq!(got, vec![vec![0, 1, 3], vec![0, 1, 2], vec![1, 3, 2]]);
        let unique =
            rdkit_unique_subgraphs_of_length(&m, 3, true, &RdkitSubgraphParams::default()).unwrap();
        assert_eq!(unique, vec![vec![0, 1, 3], vec![1, 3, 2]]);
    }

    #[test]
    fn symmetry_classes() {
        let m = p("OCC(C)C");
        let ties = RdkitRankParams {
            break_ties: false,
            ..Default::default()
        };
        let r = rdkit_canonical_rank_atoms(&m, &ties).unwrap();
        assert_eq!(r[3], r[4]);
        let r = rdkit_canonical_rank_atoms(&m, &RdkitRankParams::default()).unwrap();
        assert_ne!(r[3], r[4]);
    }
    #[test]
    fn subgraph_options_match_rdkit() {
        // RDKit 2026.09.3 on [2H]C([2H])c1ccccc1 (isotopic graph H atoms).
        let m = p("[2H]C([2H])c1ccccc1");
        let no_hs = RdkitSubgraphParams::default();
        let with_hs = RdkitSubgraphParams {
            use_hs: true,
            ..Default::default()
        };
        assert_eq!(
            rdkit_subgraphs_of_length(&m, 2, &no_hs).unwrap(),
            vec![
                vec![2, 8],
                vec![2, 3],
                vec![3, 4],
                vec![3, 8],
                vec![4, 5],
                vec![5, 6],
                vec![6, 7],
                vec![7, 8]
            ]
        );
        assert_eq!(
            rdkit_subgraphs_of_length(&m, 2, &with_hs).unwrap().len(),
            11
        );
        let rooted = RdkitSubgraphParams {
            rooted_at_atom: Some(1),
            ..Default::default()
        };
        assert_eq!(
            rdkit_subgraphs_of_length(&m, 2, &rooted).unwrap(),
            vec![vec![2, 8], vec![2, 3]]
        );
        for use_bo in [false, true] {
            assert_eq!(
                rdkit_unique_subgraphs_of_length(&m, 2, use_bo, &with_hs).unwrap(),
                vec![vec![0, 2], vec![0, 1], vec![2, 8], vec![3, 4]]
            );
        }
        assert!(rdkit_subgraphs_of_length(&m, 0, &no_hs).unwrap().is_empty());
        assert!(
            rdkit_subgraphs_of_length(&m, 20, &no_hs)
                .unwrap()
                .is_empty()
        );
        assert!(matches!(
            unsupported("x"),
            RdkitSmilesError::Unsupported(d) if d == "x"
        ));
    }
}
