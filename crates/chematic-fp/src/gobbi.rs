//! Gobbi-Poppinger 2D pharmacophore fingerprint, as RDKit's
//! `Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory)`.
//!
//! Every pair and triple of distinct pharmacophore feature atoms sets one bit,
//! given by the feature families and the binned topological distances between
//! the atoms. The feature definitions and bins follow RDKit's
//! `Chem/Pharm2D/Gobbi_Pharm2D.py` (BSD-3-Clause), after A. Gobbi and D.
//! Poppinger, *Biotechnol. Bioeng.* 61, 47 (1998).

use std::collections::BTreeSet;
use std::sync::LazyLock;

use chematic_core::Molecule;
use chematic_smarts::{MatchConfig, QueryMolecule, parse_smarts};

/// Bits in the fingerprint.
pub const GOBBI_PHARM2D_BITS: usize = 39972;

/// The eight feature families in RDKit's (sorted) order: acidic group,
/// aromatic attachment, basic group, acceptor, donor, hydrophobic, aliphatic
/// attachment, unusual atom.
const FEATURE_SMARTS: [&str; 8] = [
    "[$([C,S](=[O,S,P])-[O;H1])]",
    "[$([a;D3](@*)(@*)*)]",
    "[$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))]),$([N,n;X2;+0])]",
    "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N&v3;H1,H2]-[!$(*=[O,N,P,S])]),$([N;v3;H0]),$([n,o,s;+0]),F]",
    "[$([N;!H0;v3]),$([N;!H0;+1;v4]),$([O,S;H1;+0]),$([n;H1;+0])]",
    "[$([C;H2,H1](!=*)[C;H2,H1][C;H2,H1][$([C;H1,H2,H3]);!$(C=*)]),$(C([C;H2,H3])([C;H2,H3])[C;H2,H3])]",
    "[$([A;D3](@*)(@*)*)]",
    "[!#1;!#6;!#7;!#8;!#9;!#16;!#17;!#35;!#53]",
];

/// Lower edge of the first distance bin and of the open last one: distances
/// 2, 3, ..., 7 have their own bin, 8..=99 share the seventh.
const FIRST_BIN: u32 = 2;
const LAST_BIN: u32 = 6;
const MAX_DISTANCE: u32 = 100;
const BIN_BOUNDS: [(u32, u32); 7] = [(2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 100)];

struct Layout {
    queries: Vec<QueryMolecule>,
    /// Rank of the sorted family multiset `(a, b)` and `(a, b, c)`.
    pair_rank: [[u16; 8]; 8],
    triple_rank: [[[u16; 8]; 8]; 8],
    /// Rank of a binned distance triple among those satisfying the triangle
    /// inequality; `u16::MAX` for the rest.
    scaffold_rank: [u16; 343],
    scaffolds: usize,
    triple_start: usize,
}

static LAYOUT: LazyLock<Layout> = LazyLock::new(|| {
    let queries = FEATURE_SMARTS
        .iter()
        .map(|s| parse_smarts(s).unwrap_or_else(|e| panic!("built-in feature '{s}': {e}")))
        .collect();
    let mut pair_rank = [[0u16; 8]; 8];
    let mut triple_rank = [[[0u16; 8]; 8]; 8];
    let (mut pairs, mut triples) = (0u16, 0u16);
    for a in 0..8 {
        for b in a..8 {
            pair_rank[a][b] = pairs;
            pairs += 1;
            for rank in &mut triple_rank[a][b][b..] {
                *rank = triples;
                triples += 1;
            }
        }
    }
    // RDKit's binned triangle inequality uses each bin's upper bound for the
    // two short sides and the lower bound for the third.
    let fits = |x: usize, y: usize, z: usize| BIN_BOUNDS[x].1 + BIN_BOUNDS[y].1 >= BIN_BOUNDS[z].0;
    let mut scaffold_rank = [u16::MAX; 343];
    let mut scaffolds = 0;
    for x in 0..7 {
        for y in 0..7 {
            for z in 0..7 {
                if fits(x, y, z) && fits(y, z, x) && fits(z, x, y) {
                    scaffold_rank[49 * x + 7 * y + z] = scaffolds as u16;
                    scaffolds += 1;
                }
            }
        }
    }
    Layout {
        queries,
        pair_rank,
        triple_rank,
        scaffold_rank,
        scaffolds,
        triple_start: usize::from(pairs) * BIN_BOUNDS.len(),
    }
});

/// The bins of a triangle in RDKit's canonical order (`OrderTriangle`): the
/// order of the distances within identical families does not matter.
fn order_triangle(families: [usize; 3], d: [u32; 3]) -> [u32; 3] {
    let [a, b, c] = families;
    if a != b && b != c && a != c {
        return d;
    }
    let order: [usize; 3] = if a == b && b == c {
        let sums = [d[0] + d[1], d[0] + d[2], d[1] + d[2]];
        let max = sums[0].max(sums[1]).max(sums[2]);
        if sums[0] == max {
            if d[0] > d[1] { [0, 1, 2] } else { [1, 0, 2] }
        } else if sums[1] == max {
            if d[0] > d[2] { [0, 2, 1] } else { [2, 0, 1] }
        } else if d[1] > d[2] {
            [1, 2, 0]
        } else {
            [2, 1, 0]
        }
    } else if a == b {
        if d[1] > d[2] { [0, 1, 2] } else { [0, 2, 1] }
    } else if a == c {
        if d[0] > d[2] { [0, 1, 2] } else { [2, 1, 0] }
    } else if d[0] > d[1] {
        [0, 1, 2]
    } else {
        [1, 0, 2]
    };
    order.map(|i| d[i])
}

fn bin_of(distance: u32) -> Option<u32> {
    (FIRST_BIN..MAX_DISTANCE)
        .contains(&distance)
        .then(|| (distance - FIRST_BIN).min(LAST_BIN))
}

/// Atoms of each feature family, ascending.
fn feature_atoms(mol: &Molecule) -> [Vec<usize>; 8] {
    let rings = chematic_perception::find_sssr(mol);
    let config = MatchConfig {
        max_visit_budget: Some(10_000_000),
        ..Default::default()
    };
    std::array::from_fn(|family| {
        let (matches, _) = chematic_smarts::find_matches_with_rings_and_config_checked(
            &LAYOUT.queries[family],
            mol,
            &rings,
            &config,
        );
        let mut atoms: Vec<usize> = matches
            .iter()
            .filter_map(|m| m.get(&0).map(|a| a.0 as usize))
            .collect();
        atoms.sort_unstable();
        atoms.dedup();
        atoms
    })
}

/// Topological distance from `from` to every atom (`u32::MAX` if unreachable).
fn distances_from(mol: &Molecule, from: usize) -> Vec<u32> {
    let mut dist = vec![u32::MAX; mol.atom_count()];
    dist[from] = 0;
    let mut queue = std::collections::VecDeque::from([from]);
    while let Some(a) = queue.pop_front() {
        for (next, _) in mol.neighbors(chematic_core::AtomIdx(a as u32)) {
            let next = next.0 as usize;
            if dist[next] == u32::MAX {
                dist[next] = dist[a] + 1;
                queue.push_back(next);
            }
        }
    }
    dist
}

fn on_bits(mol: &Molecule) -> BTreeSet<usize> {
    let layout = &*LAYOUT;
    let features = feature_atoms(mol);
    let mut dist: Vec<Option<Vec<u32>>> = vec![None; mol.atom_count()];
    for &a in features.iter().flatten() {
        if dist[a].is_none() {
            dist[a] = Some(distances_from(mol, a));
        }
    }
    // Every (family, atom) entry; a proto-pharmacophore is a family multiset
    // with distinct atoms, atoms ascending within a family.
    let entries: Vec<(usize, usize)> = features
        .iter()
        .enumerate()
        .flat_map(|(f, atoms)| atoms.iter().map(move |&a| (f, a)))
        .collect();
    let bin = |a: usize, b: usize| dist[a].as_ref().and_then(|d| bin_of(d[b]));
    let mut bits = BTreeSet::new();
    for (i, &(fa, a)) in entries.iter().enumerate() {
        for (j, &(fb, b)) in entries.iter().enumerate().skip(i + 1) {
            if a == b {
                continue;
            }
            let Some(ab) = bin(a, b) else { continue };
            bits.insert(usize::from(layout.pair_rank[fa][fb]) * BIN_BOUNDS.len() + ab as usize);
            for &(fc, c) in &entries[j + 1..] {
                if c == a || c == b {
                    continue;
                }
                let (Some(ac), Some(bc)) = (bin(a, c), bin(b, c)) else {
                    continue;
                };
                let actual = |x: usize, y: usize| dist[x].as_ref().map_or(0, |d| d[y]);
                let ordered =
                    order_triangle([fa, fb, fc], [actual(a, b), actual(a, c), actual(b, c)]);
                debug_assert!(ac <= LAST_BIN && bc <= LAST_BIN);
                let [x, y, z] = ordered.map(|d| (d - FIRST_BIN).min(LAST_BIN) as usize);
                let scaffold = layout.scaffold_rank[49 * x + 7 * y + z];
                if scaffold == u16::MAX {
                    continue;
                }
                bits.insert(
                    layout.triple_start
                        + usize::from(layout.triple_rank[fa][fb][fc]) * layout.scaffolds
                        + usize::from(scaffold),
                );
            }
        }
    }
    bits
}

/// The set bits of the Gobbi-Poppinger 2D pharmacophore fingerprint,
/// ascending, out of [`GOBBI_PHARM2D_BITS`].
pub fn gobbi_pharm2d(mol: &Molecule) -> Vec<usize> {
    if let Some(h) = chematic_smiles::rdkit_hydrogen_suppressed(mol) {
        return gobbi_pharm2d(&h);
    }
    chematic_perception::with_rdkit_parity_view(mol, |view| {
        on_bits(view.unwrap_or(mol)).into_iter().collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(smiles: &str) -> Vec<usize> {
        gobbi_pharm2d(&chematic_smiles::parse(smiles).unwrap())
    }

    /// RDKit 2026.09.3 `Gen2DFingerprint(mol, Gobbi_Pharm2D.factory)`.
    #[test]
    fn matches_rdkit_reference() {
        let aspirin = bits("CC(=O)Oc1ccccc1C(=O)O");
        assert_eq!(aspirin.len(), 29);
        assert_eq!(
            aspirin[..12],
            [7, 22, 24, 70, 71, 72, 77, 78, 147, 149, 151, 154]
        );
        let alanine = bits("C[C@@H](N)C(=O)O");
        assert_eq!(alanine.len(), 12);
        assert_eq!(
            alanine[..12],
            [
                14, 21, 28, 113, 120, 148, 154, 155, 183, 23802, 28767, 30086
            ]
        );
        assert_eq!(bits("C"), Vec::<usize>::new());
    }

    #[test]
    fn size_is_rdkits() {
        let layout = &*LAYOUT;
        assert_eq!(layout.scaffolds, 331);
        assert_eq!(
            layout.triple_start + 120 * layout.scaffolds,
            GOBBI_PHARM2D_BITS
        );
    }
}
