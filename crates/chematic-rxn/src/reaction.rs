use std::collections::HashMap;

use chematic_core::{AtomIdx, Molecule};
use chematic_smiles::{parse as parse_smiles, write as write_smiles};
mod query_atoms;
pub use query_atoms::{expand_atomic_number_primitives, normalize_product_query_atoms};
pub(crate) use query_atoms::{
    expand_atomic_number_primitives_rdkit, normalize_product_query_atoms_reading,
};

/// A chemical reaction with reactants, agents, and products.
pub struct Reaction {
    pub reactants: Vec<Molecule>,
    pub agents: Vec<Molecule>,
    pub products: Vec<Molecule>,
}

/// Resource limits for parsing untrusted reaction SMILES.
#[derive(Debug, Clone, Copy)]
pub struct ReactionParseLimits {
    /// Maximum UTF-8 input size in bytes.
    pub max_input_bytes: usize,
    /// Maximum number of non-empty dot-separated components per side.
    pub max_components_per_side: usize,
    /// Maximum atoms in one component.
    pub max_atoms_per_molecule: usize,
    /// Maximum bonds in one component.
    pub max_bonds_per_molecule: usize,
}

impl Default for ReactionParseLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 16 * 1024 * 1024,
            max_components_per_side: 10_000,
            max_atoms_per_molecule: 100_000,
            max_bonds_per_molecule: 200_000,
        }
    }
}

/// Error type for reaction SMILES parsing.
#[derive(Debug)]
#[non_exhaustive]
pub enum RxnError {
    /// The string does not contain two `>` delimiters (reaction arrow).
    MissingArrow,
    /// The reaction exceeded a configured resource limit.
    ResourceLimit {
        resource: &'static str,
        actual: usize,
        limit: usize,
    },
    /// A SMILES component failed to parse.
    SmilesParse { part: String, source: String },
    /// An atomic-number SMARTS primitive could not be expanded safely.
    UnsupportedAtomicNumberPrimitive { primitive: String },
    /// Expanding aromatic/aliphatic alternatives would exceed the safety cap.
    AtomicNumberExpansionLimit { actual: usize, limit: usize },
    /// A reactant template that is not SMILES-compatible also failed to parse
    /// as SMARTS.
    SmartsParse { part: String, source: String },
    /// A SMARTS-only reactant template uses a feature the reaction engine
    /// does not interpret (tetrahedral or double-bond stereo).
    UnsupportedReactantTemplate { part: String, reason: &'static str },
    /// A product template atom uses a SMARTS feature that cannot be applied
    /// as a product specification.
    UnsupportedProductPrimitive { primitive: String },
}

impl core::fmt::Display for RxnError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::MissingArrow => write!(f, "reaction SMILES must contain '>>'"),
            Self::ResourceLimit {
                resource,
                actual,
                limit,
            } => write!(
                f,
                "reaction {resource} exceeds limit {limit} (got {actual})"
            ),
            Self::SmilesParse { part, source } => {
                write!(f, "failed to parse SMILES '{part}': {source}")
            }
            Self::UnsupportedAtomicNumberPrimitive { primitive } => write!(
                f,
                "unsupported atomic-number SMARTS primitive '{primitive}'; expected [#N] or [#N:map]"
            ),
            Self::AtomicNumberExpansionLimit { actual, limit } => write!(
                f,
                "atomic-number SMARTS expansion exceeds limit {limit} (got {actual})"
            ),
            Self::SmartsParse { part, source } => {
                write!(f, "failed to parse reactant SMARTS '{part}': {source}")
            }
            Self::UnsupportedReactantTemplate { part, reason } => {
                write!(f, "unsupported reactant template '{part}': {reason}")
            }
            Self::UnsupportedProductPrimitive { primitive } => write!(
                f,
                "unsupported product template atom '{primitive}': only element, isotope, \
                 charge, chirality, H count (`H<n>` or `;H<n>`) and an atom map can be applied"
            ),
        }
    }
}

/// Product-template bracket atoms are specifications, not queries. Following
/// RDKit's reaction semantics (issue #734), a product bracket atom that is not
/// valid SMILES is read as SMARTS and rewritten to the parts a product can
/// apply: element (and aromaticity when spelled), isotope, chirality, H count,
/// charge and atom map. Query-only features — `X`, `D`, `R`, `r`, `x`, `v`,
/// `h`, `^`, recursive `$()`, and `,`/`!` alternatives — constrain nothing in
/// a product and are dropped (`[OX2H1:2]` becomes `[OH1:2]`, `[C;H3:1]`
/// becomes `[CH3:1]`, `[#6;X4:1]` becomes `[#6:1]`). A mapped atom whose
/// query names no single element keeps the matched reactant atom's element
/// (`[c,n:1]` becomes `[*:1]`); an unmapped one cannot be built and is an
/// [`RxnError::UnsupportedProductPrimitive`] error rather than a dummy atom.
/// Reactant and agent parts, and every SMILES-valid product atom, are
/// returned unchanged.
/// An atom-map label's number (`"01"` and `"1"` are the same map); a label
/// that is not a number keeps a distinct sentinel.
fn map_number(label: &str) -> u64 {
    label.parse().unwrap_or(u64::MAX)
}

/// Byte offsets of the reaction-arrow `>` separators in `s`: top-level `>`
/// characters outside bracket atoms that are not the head of a dative bond
/// `->` (a `->` directly followed by `>` is a bond then the arrow).
pub(crate) fn reaction_separators(s: &str) -> Vec<usize> {
    let b = s.as_bytes();
    let mut depth = 0usize;
    let mut out: Vec<usize> = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'[' => depth += 1,
            b']' => depth = depth.saturating_sub(1),
            b'>' if depth == 0 => {
                let dative = i > 0
                    && b[i - 1] == b'-'
                    && b.get(i + 1) != Some(&b'>')
                    && out.last() != Some(&(i - 1));
                if !dative {
                    out.push(i);
                }
            }
            _ => {}
        }
    }
    out
}

/// `reactants>agents>products` split at the first two arrow separators
/// (see [`reaction_separators`]); `None` without two separators. The
/// product part keeps any further `>` for the caller to reject.
pub(crate) fn split_reaction_parts(s: &str) -> Option<[&str; 3]> {
    let seps = reaction_separators(s);
    let (&a, &b) = (seps.first()?, seps.get(1)?);
    Some([&s[..a], &s[a + 1..b], &s[b + 1..]])
}

impl std::error::Error for RxnError {}

/// Parse a reaction SMILES string of the form `"reactants>agents>products"`.
///
/// - `>` splits the string into 3 parts (reactants, agents, products).
/// - Each part is a dot-separated list of SMILES; empty parts yield empty `Vec`s.
/// - `"R>>P"` is the standard form with empty agents section.
/// - Returns `Err(RxnError::MissingArrow)` if fewer than two `>` delimiters are found.
pub fn parse_reaction(s: &str) -> Result<Reaction, RxnError> {
    parse_reaction_with_limits(s, &ReactionParseLimits::default())
}

/// Parse a reaction SMILES while enforcing input and per-component limits.
pub fn parse_reaction_with_limits(
    s: &str,
    limits: &ReactionParseLimits,
) -> Result<Reaction, RxnError> {
    parse_reaction_sides(s, limits, parse_smiles)
}

/// [`parse_reaction`] for the sides of a SMIRKS template: components are
/// read with [`chematic_smiles::parse_template`], which keeps a template
/// atom that no molecule could have (#769); applying the template refuses
/// such a product instead.
pub(crate) fn parse_reaction_template(s: &str) -> Result<Reaction, RxnError> {
    parse_reaction_sides(
        s,
        &ReactionParseLimits::default(),
        chematic_smiles::parse_template,
    )
}

fn parse_reaction_sides(
    s: &str,
    limits: &ReactionParseLimits,
    parse_smiles: fn(&str) -> Result<Molecule, chematic_smiles::SmilesError>,
) -> Result<Reaction, RxnError> {
    if s.len() > limits.max_input_bytes {
        return Err(RxnError::ResourceLimit {
            resource: "input bytes",
            actual: s.len(),
            limit: limits.max_input_bytes,
        });
    }
    // Three parts need two arrow separators (a dative `->` is not one).
    let Some(parts) = split_reaction_parts(s) else {
        return Err(RxnError::MissingArrow);
    };

    let parse_part = |side: &'static str, s: &str| -> Result<Vec<Molecule>, RxnError> {
        if s.is_empty() {
            return Ok(Vec::new());
        }
        let components: Vec<&str> = s.split('.').filter(|p| !p.is_empty()).collect();
        if components.len() > limits.max_components_per_side {
            return Err(RxnError::ResourceLimit {
                resource: side,
                actual: components.len(),
                limit: limits.max_components_per_side,
            });
        }
        components
            .into_iter()
            .filter(|p| !p.is_empty())
            .map(|p| {
                let molecule = parse_smiles(p).map_err(|e| RxnError::SmilesParse {
                    part: p.to_string(),
                    source: e.to_string(),
                })?;
                if molecule.atom_count() > limits.max_atoms_per_molecule {
                    return Err(RxnError::ResourceLimit {
                        resource: "atoms per molecule",
                        actual: molecule.atom_count(),
                        limit: limits.max_atoms_per_molecule,
                    });
                }
                if molecule.bond_count() > limits.max_bonds_per_molecule {
                    return Err(RxnError::ResourceLimit {
                        resource: "bonds per molecule",
                        actual: molecule.bond_count(),
                        limit: limits.max_bonds_per_molecule,
                    });
                }
                Ok(molecule)
            })
            .collect()
    };

    Ok(Reaction {
        reactants: parse_part("reactants", parts[0])?,
        agents: parse_part("agents", parts[1])?,
        products: parse_part("products", parts[2])?,
    })
}

/// Serialize a `Reaction` back to a reaction SMILES string.
pub fn write_reaction(rxn: &Reaction) -> String {
    let join = |mols: &[Molecule]| -> String {
        mols.iter().map(write_smiles).collect::<Vec<_>>().join(".")
    };
    format!(
        "{}>{}>{}",
        join(&rxn.reactants),
        join(&rxn.agents),
        join(&rxn.products),
    )
}

/// The center of a chemical reaction: changed atoms and bonds.
#[derive(Debug, Clone)]
pub struct ReactionCenter {
    /// Bonds present in reactants but not in products (broken bonds).
    pub broken_bonds: Vec<(AtomIdx, AtomIdx)>,
    /// Bonds present in products but not in reactants (formed bonds).
    pub formed_bonds: Vec<(AtomIdx, AtomIdx)>,
    /// Atoms whose element, charge, or aromaticity changed between reactants and products.
    /// Uses reactant-side indexing.
    pub changed_atoms: Vec<AtomIdx>,
}

/// Identify the reaction center: bonds broken/formed and atoms changed.
///
/// Uses atom_map numbers (if present) to match reactant atoms to product atoms.
/// For each mapped atom pair:
/// - Compares bond connectivity to identify broken/formed bonds.
/// - Compares element, charge, aromaticity to identify changed atoms.
///
/// Returns empty vecs if atoms lack atom_map annotations.
pub fn find_reaction_center(rxn: &Reaction) -> ReactionCenter {
    let reactant_map = mapped_atoms(&rxn.reactants);
    let product_map = mapped_atoms(&rxn.products);
    if reactant_map.is_empty() {
        return ReactionCenter {
            broken_bonds: Vec::new(),
            formed_bonds: Vec::new(),
            changed_atoms: Vec::new(),
        };
    }
    ReactionCenter {
        broken_bonds: missing_mapped_bonds(
            &rxn.reactants,
            &reactant_map,
            &rxn.products,
            &product_map,
        ),
        formed_bonds: missing_mapped_bonds(
            &rxn.products,
            &product_map,
            &rxn.reactants,
            &reactant_map,
        ),
        changed_atoms: changed_mapped_atoms(rxn, &reactant_map, &product_map),
    }
}

type AtomMapIndex = HashMap<u16, (usize, AtomIdx)>;

fn mapped_atoms(molecules: &[Molecule]) -> AtomMapIndex {
    let mut index = HashMap::new();
    for (molecule_index, molecule) in molecules.iter().enumerate() {
        for (atom_index, atom) in molecule.atoms() {
            if let Some(map_number) = atom.atom_map {
                index.insert(map_number, (molecule_index, atom_index));
            }
        }
    }
    index
}

fn missing_mapped_bonds(
    source_molecules: &[Molecule],
    source_map: &AtomMapIndex,
    target_molecules: &[Molecule],
    target_map: &AtomMapIndex,
) -> Vec<(AtomIdx, AtomIdx)> {
    let mut missing = Vec::new();
    for map_number in source_map.keys() {
        let (source_molecule_index, source_atom) = source_map[map_number];
        let source_molecule = &source_molecules[source_molecule_index];
        for (source_neighbor, _) in source_molecule.neighbors(source_atom) {
            if let Some(neighbor_map) = source_molecule.atom(source_neighbor).atom_map
                && neighbor_map > *map_number
            {
                let exists = target_map.get(map_number).is_some_and(
                    |&(target_molecule_index, target_atom)| {
                        target_map
                            .get(&neighbor_map)
                            .is_some_and(|&(_, target_neighbor)| {
                                target_molecules[target_molecule_index]
                                    .bond_between(target_atom, target_neighbor)
                                    .is_some()
                            })
                    },
                );
                if !exists {
                    missing.push((source_atom, source_neighbor));
                }
            }
        }
    }
    missing
}

fn changed_mapped_atoms(
    reaction: &Reaction,
    reactant_map: &AtomMapIndex,
    product_map: &AtomMapIndex,
) -> Vec<AtomIdx> {
    let mut changed = Vec::new();
    for map_number in reactant_map.keys() {
        let (reactant_molecule, reactant_atom) = reactant_map[map_number];
        let Some(&(product_molecule, product_atom)) = product_map.get(map_number) else {
            continue;
        };
        let before = reaction.reactants[reactant_molecule].atom(reactant_atom);
        let after = reaction.products[product_molecule].atom(product_atom);
        if before.element != after.element
            || before.charge != after.charge
            || before.aromatic != after.aromatic
        {
            changed.push(reactant_atom);
        }
    }
    changed
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::AtomIdx;

    #[test]
    fn dative_bonds_are_not_reaction_arrows(/* issue #734 bug check */) {
        assert_eq!(reaction_separators("[N:1]->[Pt:2]>>[N:1]"), vec![13, 14]);
        assert_eq!(reaction_separators("[Pt]<-N>[Pd]>N->[Pt]"), vec![7, 12]);
        // `->` directly followed by `>` is a bond end then the arrow.
        assert_eq!(reaction_separators("C->>C"), vec![2, 3]);
        assert_eq!(
            split_reaction_parts("N->[Pt]>>N.[Pt]"),
            Some(["N->[Pt]", "", "N.[Pt]"])
        );
        let rxn = parse_reaction("N->[Pt]>>N.[Pt]").unwrap();
        assert_eq!(rxn.reactants.len(), 1);
        assert_eq!(rxn.products.len(), 2);
        let query = crate::query::parse_reaction_smarts("[N:1]->[Pt:2]>>[N:1].[Pt:2]").unwrap();
        assert_eq!(query.reactant_patterns.len(), 1);
        assert_eq!(query.product_patterns.len(), 2);
    }

    #[test]
    fn test_simple_reaction() {
        let rxn = parse_reaction("[Na+].[Cl-]>>[Na+].[Cl-]").unwrap();
        assert_eq!(rxn.reactants.len(), 2);
        assert_eq!(rxn.agents.len(), 0);
        assert_eq!(rxn.products.len(), 2);
    }

    #[test]
    fn test_one_to_one() {
        let rxn = parse_reaction("CC>>CC").unwrap();
        assert_eq!(rxn.reactants.len(), 1);
        assert_eq!(rxn.agents.len(), 0);
        assert_eq!(rxn.products.len(), 1);
    }

    #[test]
    fn test_with_agent() {
        let rxn = parse_reaction("CC>O>CC=O").unwrap();
        assert_eq!(rxn.reactants.len(), 1);
        assert_eq!(rxn.agents.len(), 1);
        assert_eq!(rxn.products.len(), 1);
        // agent is water (O) — one heavy atom
        assert_eq!(rxn.agents[0].atom_count(), 1);
    }

    #[test]
    fn test_two_reactants() {
        let rxn = parse_reaction("C.C>>CC").unwrap();
        assert_eq!(rxn.reactants.len(), 2);
        assert_eq!(rxn.agents.len(), 0);
        assert_eq!(rxn.products.len(), 1);
    }

    #[test]
    fn test_empty_reaction() {
        let rxn = parse_reaction(">>").unwrap();
        assert_eq!(rxn.reactants.len(), 0);
        assert_eq!(rxn.agents.len(), 0);
        assert_eq!(rxn.products.len(), 0);
    }

    #[test]
    fn test_missing_arrow_error() {
        // "CC>CC" has only one ">" → splitn(3, '>') gives 2 parts → MissingArrow
        let err = parse_reaction("CC>CC");
        assert!(matches!(err, Err(RxnError::MissingArrow)));
    }

    #[test]
    fn test_invalid_smiles_error() {
        // "[X]" has an unrecognised element symbol → SmilesParse error
        let err = parse_reaction("[X]>>C");
        assert!(matches!(err, Err(RxnError::SmilesParse { .. })));
    }

    #[test]
    fn test_atom_map_preserved() {
        // [CH3:1] has atom_map = 1
        let rxn = parse_reaction("[CH3:1]>>[CH3:1]").unwrap();
        assert_eq!(rxn.reactants[0].atom(AtomIdx(0)).atom_map, Some(1));
        assert_eq!(rxn.products[0].atom(AtomIdx(0)).atom_map, Some(1));
    }

    #[test]
    fn test_product_atom_count() {
        let rxn = parse_reaction("CC>>CCO").unwrap();
        assert_eq!(rxn.products[0].atom_count(), 3); // C, C, O
    }

    #[test]
    fn test_empty_agents() {
        let rxn = parse_reaction("C>>C").unwrap();
        assert_eq!(rxn.agents.len(), 0);
    }

    #[test]
    fn test_complex_reaction() {
        // aspirin synthesis-like
        let rxn = parse_reaction("OC(=O)c1ccccc1.CC(=O)O>>CC(=O)Oc1ccccc1C(=O)O");
        assert!(rxn.is_ok());
        let rxn = rxn.unwrap();
        assert_eq!(rxn.reactants.len(), 2);
        assert_eq!(rxn.products.len(), 1);
    }

    #[test]
    fn test_reactant_only() {
        let rxn = parse_reaction("C>>").unwrap();
        assert_eq!(rxn.reactants.len(), 1);
        assert_eq!(rxn.products.len(), 0);
    }

    #[test]
    fn test_multi_product() {
        let rxn = parse_reaction(">>C.C").unwrap();
        assert_eq!(rxn.products.len(), 2);
    }

    #[test]
    fn test_roundtrip() {
        let s = "CC>>CC=O";
        let rxn = parse_reaction(s).unwrap();
        let written = write_reaction(&rxn);
        let rxn2 = parse_reaction(&written).unwrap();
        assert_eq!(rxn.reactants.len(), rxn2.reactants.len());
        assert_eq!(rxn.products.len(), rxn2.products.len());
        assert_eq!(
            rxn.reactants[0].atom_count(),
            rxn2.reactants[0].atom_count()
        );
    }

    #[test]
    fn test_write_reaction_format() {
        let rxn = parse_reaction("CC>O>CC=O").unwrap();
        let s = write_reaction(&rxn);
        // Standard reaction SMILES format: "reactants>agents>products"
        assert!(s.contains('>'), "written reaction should contain '>'");
        // Should have exactly 2 '>' characters
        assert_eq!(s.chars().filter(|&c| c == '>').count(), 2);
    }

    #[test]
    fn test_parse_reaction_limits_reject_input_and_components() {
        let limits = ReactionParseLimits {
            max_input_bytes: 3,
            ..ReactionParseLimits::default()
        };
        assert!(matches!(
            parse_reaction_with_limits("C>>C", &limits),
            Err(RxnError::ResourceLimit {
                resource: "input bytes",
                ..
            })
        ));

        let limits = ReactionParseLimits {
            max_components_per_side: 1,
            ..ReactionParseLimits::default()
        };
        assert!(matches!(
            parse_reaction_with_limits("C.C>>C", &limits),
            Err(RxnError::ResourceLimit {
                resource: "reactants",
                ..
            })
        ));
    }

    #[test]
    fn test_parse_reaction_limits_reject_component_size() {
        let limits = ReactionParseLimits {
            max_atoms_per_molecule: 1,
            ..ReactionParseLimits::default()
        };
        assert!(matches!(
            parse_reaction_with_limits("CC>>C", &limits),
            Err(RxnError::ResourceLimit {
                resource: "atoms per molecule",
                ..
            })
        ));
    }

    #[test]
    fn expands_atomic_number_primitives_and_preserves_maps() {
        let variants = expand_atomic_number_primitives("[#7:2][#6]").unwrap();
        assert_eq!(
            variants,
            vec![
                "[N:2][C]".to_string(),
                "[N:2][c]".to_string(),
                "[n:2][C]".to_string(),
                "[n:2][c]".to_string(),
            ]
        );
    }

    #[test]
    fn expands_multi_hydrogen_constraint() {
        // `;H<n>` with any single digit is a supported H count now (#734).
        assert_eq!(
            expand_atomic_number_primitives("[#7;H2:1]").unwrap(),
            vec!["[NH2:1]".to_string(), "[nH2:1]".to_string()],
        );
    }

    #[test]
    fn leaves_compound_reactant_primitive_for_smarts_parser() {
        // A non-H compound primitive on the reactant side is passed through
        // verbatim for the SMARTS template parser (#734)...
        assert_eq!(
            expand_atomic_number_primitives("[#7;X3:1]>>[N:1]").unwrap(),
            vec!["[#7;X3:1]>>[N:1]".to_string()],
        );
        // ...and on the product side its query-only part is dropped, as in
        // RDKit: a product atom is a specification, not a query.
        assert_eq!(
            expand_atomic_number_primitives("[#7:1]>>[#7;X3:1]").unwrap(),
            vec!["[N:1]>>[N:1]".to_string(), "[n:1]>>[n:1]".to_string()],
        );
        // An unmapped product atom naming no single element cannot be built.
        assert!(matches!(
            expand_atomic_number_primitives("[#7:1]>>[#7:1][#6,#7]"),
            Err(RxnError::UnsupportedProductPrimitive { .. })
        ));
    }

    #[test]
    fn product_query_atoms_reduce_to_specifications() {
        // Issue #734: RDKit-style product templates. Query-only features are
        // dropped; element, aromaticity, isotope, chirality, H count, charge
        // and map are kept.
        for (smirks, expected) in [
            (
                "[c:1][OX2:2][CH3:3]>>[c:1][OX2H1:2]",
                "[c:1][OX2:2][CH3:3]>>[c:1][OH1:2]",
            ),
            ("[C:1]>>[C;H3:1]", "[C:1]>>[CH3:1]"),
            ("[C:1]>>[CX4;!R:1]", "[C:1]>>[C:1]"),
            ("[N:1]>>[N+;H3:1]", "[N:1]>>[NH3+1:1]"),
            ("[C:1]>>[13C@;X4:1]", "[C:1]>>[13C@:1]"),
            ("[O:1]>>[O:1][CX4]", "[O:1]>>[O:1][C]"),
            ("[#6;X4:1]>>[#6;X4:1]O", "[#6;X4:1]>>[#6:1]O"),
            // A mapped atom without a single element keeps the reactant's.
            ("[C:1]>>[C,N:1]", "[C:1]>>[*:1]"),
            ("[C:1]>>[$(C):1]", "[C:1]>>[*:1]"),
            // Reactant side and SMILES-valid product atoms are untouched.
            ("[CX4:1][OH]>>[C:1]=O", "[CX4:1][OH]>>[C:1]=O"),
        ] {
            assert_eq!(
                normalize_product_query_atoms(smirks).unwrap(),
                expected,
                "{smirks}"
            );
        }
        for smirks in ["[O:1]>>[O:1][C,N]", "[O:1]>>[O:1][$(C)]", "[C:1]>>[C;N:1]"] {
            assert!(
                matches!(
                    normalize_product_query_atoms(smirks),
                    Err(RxnError::UnsupportedProductPrimitive { .. })
                ),
                "{smirks}"
            );
        }
    }

    #[test]
    fn expands_single_hydrogen_constraint_and_preserves_maps() {
        let variants = expand_atomic_number_primitives("[#7;H1:2][#6;H1]").unwrap();
        assert_eq!(
            variants,
            vec![
                "[NH:2][CH]".to_string(),
                "[NH:2][cH]".to_string(),
                "[nH:2][CH]".to_string(),
                "[nH:2][cH]".to_string(),
            ]
        );
    }
}
