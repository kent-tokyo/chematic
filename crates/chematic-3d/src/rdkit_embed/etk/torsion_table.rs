//! The experimental-torsion tables and the screen that skips patterns
//! which cannot give a term.

use std::cell::OnceCell;
use std::collections::HashMap;
use std::sync::OnceLock;

use chematic_smarts::{AtomQuery, QueryMolecule};

use super::super::substruct::{Target, query_adj};
use super::super::torsion_prefs::{
    TORSION_PREFERENCES_MACROCYCLES, TORSION_PREFERENCES_SMALL_RINGS, TORSION_PREFERENCES_V1,
    TORSION_PREFERENCES_V2,
};

/// One parsed line of a torsion table (`ExpTorsionAngle`).
pub(crate) struct ExpTorsionAngle {
    pub smarts: String,
    pub pattern: QueryMolecule,
    /// query atom indices of map numbers 1..4
    pub idx: [usize; 4],
    pub signs: [i32; 6],
    pub v: [f64; 6],
    /// [`query_adj`] of `pattern`.
    pub(super) adj: Vec<Vec<(usize, usize)>>,
    /// Per query atom, its index in [`TorsionTable::atom_queries`].
    pub(super) atom_ids: Vec<usize>,
    /// The query bond between map numbers 2 and 3.
    central: usize,
}

/// A torsion table, and the distinct atom queries of its patterns.
pub(super) struct TorsionTable {
    pub(super) angles: Vec<ExpTorsionAngle>,
    atom_queries: Vec<AtomQuery>,
}

fn parse_table(data: &str) -> TorsionTable {
    let mut out = Vec::new();
    let mut atom_queries = Vec::new();
    let mut ids: HashMap<String, usize> = HashMap::new();
    for line in data.split('\n') {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut tok = line.split(' ').filter(|t| !t.is_empty());
        let smarts = tok.next().expect("smarts").to_string();
        let mut signs = [0i32; 6];
        let mut v = [0f64; 6];
        for i in 0..6 {
            signs[i] = tok.next().expect("sign").parse().expect("int");
            v[i] = tok.next().expect("V").parse().expect("double");
        }
        let pattern = chematic_smarts::parse_smarts(&smarts)
            .unwrap_or_else(|e| panic!("torsion SMARTS {smarts}: {e:?}"));
        let mut idx = [0usize; 4];
        for (i, a) in pattern.atoms.iter().enumerate() {
            if let Some(n) = a.atom_map
                && (1..5).contains(&n)
            {
                idx[usize::from(n) - 1] = i;
            }
        }
        let atom_ids = pattern
            .atoms
            .iter()
            .map(|a| {
                *ids.entry(format!("{:?}", a.query)).or_insert_with(|| {
                    atom_queries.push(a.query.clone());
                    atom_queries.len() - 1
                })
            })
            .collect();
        let adj = query_adj(&pattern);
        let central = adj[idx[1]]
            .iter()
            .find(|&&(_, other)| other == idx[2])
            .expect("bond between map numbers 2 and 3")
            .0;
        out.push(ExpTorsionAngle {
            smarts,
            pattern,
            idx,
            signs,
            v,
            adj,
            atom_ids,
            central,
        });
    }
    TorsionTable {
        angles: out,
        atom_queries,
    }
}

/// Which target atoms match each atom query of a table, filled as needed:
/// the patterns share most of their atom queries.
pub(super) struct AtomRows<'a> {
    target: &'a Target<'a>,
    queries: &'a [AtomQuery],
    rows: Vec<OnceCell<Vec<bool>>>,
}

impl<'a> AtomRows<'a> {
    pub(super) fn new(target: &'a Target<'a>, table: &'a TorsionTable) -> Self {
        AtomRows {
            target,
            queries: &table.atom_queries,
            rows: vec![OnceCell::new(); table.atom_queries.len()],
        }
    }

    pub(super) fn row(&self, id: usize) -> &[bool] {
        self.rows[id].get_or_init(|| {
            (0..self.target.v.num_atoms())
                .map(|a| self.target.atom_matches(&self.queries[id], a))
                .collect()
        })
    }

    /// Whether a match of `parameter` could have one of the `open` bonds
    /// (bond, begin atom, end atom) between its central atoms.
    pub(super) fn may_match(
        &self,
        parameter: &ExpTorsionAngle,
        open: &[(usize, usize, usize)],
    ) -> bool {
        let ends = [1, 2].map(|k| self.row(parameter.atom_ids[parameter.idx[k]]));
        let bond_query = &parameter.pattern.bonds[parameter.central].query;
        open.iter().any(|&(bond, a, b)| {
            ((ends[0][a] && ends[1][b]) || (ends[0][b] && ends[1][a]))
                && self.target.bond_matches(bond_query, bond)
        }) && parameter
            .atom_ids
            .iter()
            .all(|&id| self.row(id).contains(&true))
    }
}

/// `ExpTorsionAngleCollection::getParams(version, smallRings, macrocycles)`.
pub(super) fn params(version: u32, small_rings: bool, macrocycles: bool) -> &'static TorsionTable {
    static CACHE: OnceLock<[OnceLock<TorsionTable>; 8]> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let key = (if version == 1 { 0 } else { 4 })
        + usize::from(small_rings) * 2
        + usize::from(macrocycles);
    cache[key].get_or_init(|| {
        let mut s = String::from(if version == 1 {
            TORSION_PREFERENCES_V1
        } else {
            TORSION_PREFERENCES_V2
        });
        if small_rings {
            s.push_str(TORSION_PREFERENCES_SMALL_RINGS);
        }
        if macrocycles {
            s.push_str(TORSION_PREFERENCES_MACROCYCLES);
        }
        parse_table(&s)
    })
}

#[cfg(test)]
mod torsion_screen_tests {
    use super::super::super::substruct::{substruct_match, substruct_match_with};
    use super::*;

    /// A pattern the screen skips has no match on an open bond, and the
    /// shared atom rows give the matches of a search of its own.
    #[test]
    fn screen_skips_only_patterns_without_a_match() {
        for smiles in [
            "CCOC(=O)c1ccccc1NC(C)=O",
            "C1CCCCC1OC1CCCCCCCCCCC1",
            "CN(C)S(=O)(=O)c1ccc2[nH]ccc2c1",
            "CCCC",
        ] {
            let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
            let target = Target::new(&view);
            let table = params(2, true, true);
            let rows = AtomRows::new(&target, table);
            let open: Vec<_> = (0..view.num_bonds())
                .map(|b| (b, view.bonds[b].begin, view.bonds[b].end))
                .collect();
            for parameter in &table.angles {
                let alone = substruct_match(&target, &parameter.pattern);
                let shared =
                    substruct_match_with(&target, &parameter.pattern, &parameter.adj, |q, a| {
                        rows.row(parameter.atom_ids[q])[a]
                    });
                assert_eq!(shared, alone, "{smiles} {}", parameter.smarts);
                if !rows.may_match(parameter, &open) {
                    assert!(alone.is_empty(), "{smiles} {}", parameter.smarts);
                }
            }
        }
    }
}
