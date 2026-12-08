//! RDKit-compatible extended reduced graph (ErG) fingerprint, a port of
//! RDKit's `ReducedGraphs::GetErGFingerprint` (2026.09): 315 floats for the
//! default `fuzzIncrement` 0.3, `minPath` 1 and `maxPath` 15. The native
//! [`crate::erg_vec`] uses different feature definitions and is unchanged.

use std::collections::VecDeque;
use std::sync::OnceLock;

use chematic_core::{AtomIdx, Molecule};
use chematic_smarts::{MatchConfig, QueryMolecule};

/// RDKit 2026.09 `ReducedGraphs::smartsPatterns`: donor, acceptor, positive,
/// negative, hydrophobic (the last type also marks aliphatic ring nodes).
pub const RDKIT_ERG_SMARTS: [&str; 5] = [
    "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]",
    "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O;H0;v2]),$([O,S;v1;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o;+0;!$([o]:n);!$([o]:c:n)])]",
    "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
    "[$([C,S](=[O,S,P])-[O;H1,-1])]",
    "[$([C;D3,D4](-[CH3])-[CH3]),$([S;D2](-C)-C)]",
];

/// Length of [`rdkit_erg_fingerprint`]'s vector with the default path range.
pub const RDKIT_ERG_LEN: usize = 315;

const MIN_PATH: usize = 1;
const MAX_PATH: usize = 15;
const FUZZ: f64 = 0.3;

fn queries() -> &'static [QueryMolecule] {
    static QUERIES: OnceLock<Vec<QueryMolecule>> = OnceLock::new();
    QUERIES.get_or_init(|| {
        RDKIT_ERG_SMARTS
            .iter()
            .map(|s| chematic_smarts::parse_smarts(s).expect("RDKit ErG SMARTS parse"))
            .collect()
    })
}

/// Invalid input for [`rdkit_erg_fingerprint`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RdkitErgError(pub String);

impl std::fmt::Display for RdkitErgError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for RdkitErgError {}

/// RDKit's `rdReducedGraphs.GetErGFingerprint(mol)` (defaults).
pub fn rdkit_erg_fingerprint(mol: &Molecule) -> Result<Vec<f64>, RdkitErgError> {
    if let Some(h) = chematic_smiles::rdkit_hydrogen_suppressed(mol) {
        return rdkit_erg_fingerprint(&h);
    }
    let perceived = chematic_perception::apply_aromaticity_rdkit_parity_shared(mol);
    let mol = perceived
        .as_ref()
        .as_ref()
        .map_err(|e| RdkitErgError(format!("aromatic perception failed: {e}")))?;
    let (types, adj, removed) = reduced_graph(mol, atom_types(mol)?);
    Ok(histogram(&types, &adj, &removed))
}

/// Each pattern marks the first atom of every match.
fn atom_types(mol: &Molecule) -> Result<Vec<Vec<usize>>, RdkitErgError> {
    let n = mol.atom_count();
    let sssr = chematic_perception::find_sssr(mol);
    let config = MatchConfig {
        max_visit_budget: Some(10_000_000),
        ..Default::default()
    };
    let mut types: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (t, query) in queries().iter().enumerate() {
        let (matches, exhausted) =
            chematic_smarts::find_matches_with_rings_and_config_checked(query, mol, &sssr, &config);
        if exhausted {
            return Err(RdkitErgError(format!(
                "ErG pattern {t} exhausted its match budget"
            )));
        }
        let mut marked = vec![false; n];
        for mapping in matches {
            if let Some(atom) = mapping.get(&0) {
                marked[atom.0 as usize] = true;
            }
        }
        for (a, tv) in types.iter_mut().enumerate() {
            if marked[a] {
                tv.push(t);
            }
        }
    }
    Ok(types)
}

type ReducedGraph = (Vec<Vec<usize>>, Vec<Vec<usize>>, Vec<bool>);

/// The original atoms plus one node per ring smaller than 8 bonded to the
/// ring's atoms (aromatic type, or the last feature type for aliphatic
/// rings); degree-two ring atoms without features are removed.
fn reduced_graph(mol: &Molecule, mut types: Vec<Vec<usize>>) -> ReducedGraph {
    let n = mol.atom_count();
    let aliphatic = RDKIT_ERG_SMARTS.len() - 1;
    let aromatic = RDKIT_ERG_SMARTS.len();
    let rings: Vec<Vec<AtomIdx>> = chematic_perception::rdkit_sssr_ring_order(mol)
        .unwrap_or_else(|| chematic_perception::find_sssr(mol).rings().to_vec());
    let mut in_ring = vec![false; n];
    for ring in &rings {
        for a in ring {
            in_ring[a.0 as usize] = true;
        }
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (_, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adj[a].push(b);
        adj[b].push(a);
    }
    for ring in rings.iter().filter(|r| r.len() < 8) {
        let node = adj.len();
        adj.push(Vec::new());
        let (mut n_aromatic, mut n_sp2) = (0, 0);
        for &a in ring {
            adj[node].push(a.0 as usize);
            adj[a.0 as usize].push(node);
            if mol.atom(a).aromatic {
                n_aromatic += 1;
            } else if chematic_smarts::rdkit_hybridization(mol, a) == Some(2) {
                n_sp2 += 1;
            }
        }
        let flat = n_aromatic >= 2 || n_sp2 >= ring.len() / 2;
        types.push(vec![if flat { aromatic } else { aliphatic }]);
    }
    let mut removed = vec![false; adj.len()];
    for a in 0..n {
        removed[a] = in_ring[a] && mol.degree(AtomIdx(a as u32)) == 2 && types[a].is_empty();
    }
    (types, adj, removed)
}

/// Pair counts by type pair and distance bin, fuzzed into the next bins.
fn histogram(types: &[Vec<usize>], adj: &[Vec<usize>], removed: &[bool]) -> Vec<f64> {
    let n_types = RDKIT_ERG_SMARTS.len() + 1;
    let n_bins = MAX_PATH - MIN_PATH + 1;
    let size = n_types * (n_types + 1) / 2 * n_bins;
    let mut out = vec![0.0; size];
    let nodes: Vec<usize> = (0..adj.len())
        .filter(|&v| !removed[v] && !types[v].is_empty())
        .collect();
    for (k, &i) in nodes.iter().enumerate() {
        let dist = distances(adj, removed, i);
        for &j in &nodes[k + 1..] {
            let Some(d) = dist[j] else { continue };
            if !(MIN_PATH..=MAX_PATH).contains(&d) {
                continue;
            }
            for &ti in &types[i] {
                for &tj in &types[j] {
                    let (lo, hi) = (ti.min(tj), ti.max(tj));
                    let block = if lo > 0 {
                        lo * n_types - lo * (lo + 1) / 2
                    } else {
                        0
                    } + hi;
                    let bin = block * n_bins + (d - MIN_PATH);
                    out[bin] += 1.0;
                    if d > MIN_PATH {
                        out[bin - 1] += FUZZ;
                    }
                    if d < MAX_PATH && bin + 1 < size {
                        out[bin + 1] += FUZZ;
                    }
                }
            }
        }
    }
    out
}

/// Unweighted shortest path lengths from `start` over nodes not removed.
fn distances(adj: &[Vec<usize>], removed: &[bool], start: usize) -> Vec<Option<usize>> {
    let mut dist = vec![None; adj.len()];
    dist[start] = Some(0);
    let mut queue = VecDeque::from([start]);
    while let Some(v) = queue.pop_front() {
        let d = dist[v].unwrap_or(0);
        for &w in &adj[v] {
            if !removed[w] && dist[w].is_none() {
                dist[w] = Some(d + 1);
                queue.push_back(w);
            }
        }
    }
    dist
}

#[cfg(test)]
#[path = "rdkit_erg_tests.rs"]
mod tests;
