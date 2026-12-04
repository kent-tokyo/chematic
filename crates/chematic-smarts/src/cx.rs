//! Minimal CXSMARTS wrapper.
//!
//! CXSMARTS uses the same trailing `|...|` metadata envelope as CXSMILES.
//! The query graph is parsed by the normal SMARTS parser and supported atom
//! metadata is preserved here instead of being discarded.

use chematic_core::{AtomIdx, Molecule};
use rustc_hash::{FxHashMap, FxHashSet};

use crate::query::{AtomPrimitive, AtomQuery};
use crate::{MatchConfig, QueryMolecule, SmartsError, parse_smarts};

/// One CXSMARTS joint-ring constraint `jr:` (RDKit extension, next RDKit
/// release): some ring of the target contains every `joint` atom, and no
/// ring that contains them all contains an `excluded` atom. Every atom named
/// in a `jr:` field must also be a ring atom.
///
/// `CCCC |jr:0,1,2,-3|` asks for atoms 0-2 in one ring and atom 3 in a ring
/// but not that one.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct JointRingConstraint {
    /// Query atoms that must share a ring.
    pub joint: Vec<usize>,
    /// Query atoms that must not lie in any ring shared by all `joint` atoms.
    pub excluded: Vec<usize>,
}

/// A bond ring-count query `@{n}` / `@{n-}` / `@{-n}` / `@{n-m}` (RDKit
/// extension, next RDKit release): query bond `bond` must be an edge of at
/// least `min` and at most `max` rings of the target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct BondRingCount {
    /// Index into the query's bonds.
    pub bond: usize,
    /// Fewest rings the bond may be in.
    pub min: u8,
    /// Most rings the bond may be in (`None`: no upper bound).
    pub max: Option<u8>,
}

/// One CXSMARTS atom property entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxQueryAtomProp {
    pub atom: usize,
    pub key: String,
    pub value: String,
}

/// Parsed SMARTS query plus CX metadata.
#[derive(Debug, Clone, PartialEq)]
pub struct CxSmarts {
    pub query: QueryMolecule,
    pub atom_labels: Vec<Option<String>>,
    pub atom_props: Vec<CxQueryAtomProp>,
    pub atom_radicals: Vec<Option<u8>>,
}

impl CxSmarts {
    fn new(query: QueryMolecule) -> Self {
        let n = query.atom_count();
        Self {
            query,
            atom_labels: vec![None; n],
            atom_props: Vec::new(),
            atom_radicals: vec![None; n],
        }
    }
}

/// A (CX)SMARTS query with RDKit's next-release ring queries: bond ring
/// counts `@{n}` and CXSMARTS joint rings `jr:`. Parse it with
/// [`parse_cxsmarts_ring_query`] and match it with
/// [`find_matches`](Self::find_matches).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CxRingQuery {
    /// The query graph and CX metadata. Each `@{...}` term is a plain `@`
    /// here (`!@` for `@{0}`, `~` for a range that includes 0), and each
    /// `jr:` atom is ANDed with `R`.
    pub cx: CxSmarts,
    /// `@{...}` bond ring counts, one per query bond that has any.
    pub bond_ring_counts: Vec<BondRingCount>,
    /// `jr:` joint-ring constraints.
    pub joint_rings: Vec<JointRingConstraint>,
}

impl CxRingQuery {
    /// All matches of the query in `mol` that also satisfy the ring counts
    /// and joint rings, like RDKit's substructure search. Without either
    /// this is [`crate::find_matches_perceived`].
    ///
    /// Rings are the target's relevant cycles (RDKit 2026.09's ring list),
    /// or its symmetrized SSSR when there are more than 100,000 of them.
    /// `config.uniquify` and `config.max_matches` apply after the ring check,
    /// so a symmetric mapping that passes is never hidden by one that fails.
    pub fn find_matches(
        &self,
        mol: &Molecule,
        config: &MatchConfig,
    ) -> Vec<FxHashMap<usize, AtomIdx>> {
        let query = &self.cx.query;
        if self.bond_ring_counts.is_empty() && self.joint_rings.iter().all(|c| c.joint.is_empty()) {
            return crate::find_matches_perceived(query, mol, config);
        }
        let raw = crate::find_matches_perceived(
            query,
            mol,
            &MatchConfig {
                max_matches: None,
                uniquify: false,
                ..config.clone()
            },
        );
        let rings = target_rings(mol, MAX_RELEVANT_CYCLES);
        let members = ring_members(mol, &rings);
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        for m in raw {
            let counts_hold = self.bond_ring_counts.iter().all(|c| {
                let b = &query.bonds[c.bond];
                // A match maps every query atom.
                let (x, y) = (m[&b.atom1], m[&b.atom2]);
                let n = if mol
                    .bond_between(x, y)
                    .is_some_and(|(_, e)| e.order == chematic_core::BondOrder::Dative)
                {
                    0
                } else {
                    rings_with_edge(&rings, x, y)
                };
                n >= usize::from(c.min) && c.max.is_none_or(|max| n <= usize::from(max))
            });
            if !counts_hold || !joint_rings_hold(&self.joint_rings, &m, &members) {
                continue;
            }
            if config.uniquify {
                let mut key: Vec<u32> = m.values().map(|a| a.0).collect();
                key.sort_unstable();
                if !seen.insert(key) {
                    continue;
                }
            }
            out.push(m);
            if config.max_matches.is_some_and(|max| out.len() >= max) {
                break;
            }
        }
        out
    }
}

/// Number of `rings` (each in ring order) that have `a`–`b` as an edge.
fn rings_with_edge(rings: &[Vec<AtomIdx>], a: AtomIdx, b: AtomIdx) -> usize {
    rings
        .iter()
        .filter(|ring| {
            let n = ring.len();
            ring.iter().enumerate().any(|(i, &x)| {
                let y = ring[(i + 1) % n];
                (x == a && y == b) || (x == b && y == a)
            })
        })
        .count()
}

/// Above this many relevant cycles `jr:` uses the symmetrized SSSR.
const MAX_RELEVANT_CYCLES: usize = 100_000;

/// The target's relevant cycles, or its symmetrized SSSR past `max_cycles`.
fn target_rings(mol: &Molecule, max_cycles: usize) -> Vec<Vec<AtomIdx>> {
    chematic_perception::relevant_cycles(mol, max_cycles).unwrap_or_else(|_| {
        chematic_perception::find_symmetrized_sssr(mol)
            .rings()
            .to_vec()
    })
}

/// Per target atom, the sorted indices of the rings containing it.
fn ring_members(mol: &Molecule, rings: &[Vec<AtomIdx>]) -> Vec<Vec<u32>> {
    let mut members = vec![Vec::new(); mol.atom_count()];
    for (r, ring) in rings.iter().enumerate() {
        for a in ring {
            members[a.0 as usize].push(r as u32);
        }
    }
    members
}

/// RDKit's `MolMatchFinalCheckFunctor::checkJointRings`.
fn joint_rings_hold(
    constraints: &[JointRingConstraint],
    m: &FxHashMap<usize, AtomIdx>,
    members: &[Vec<u32>],
) -> bool {
    let rings_of = |q: usize| -> &[u32] { m.get(&q).map_or(&[], |a| &members[a.0 as usize]) };
    constraints.iter().all(|c| {
        let Some(&reference) = c.joint.iter().min_by_key(|&&q| rings_of(q).len()) else {
            return true;
        };
        let mut found = false;
        for ring in rings_of(reference) {
            let has = |q: &usize| rings_of(*q).binary_search(ring).is_ok();
            if !c.joint.iter().all(has) {
                continue;
            }
            found = true;
            if c.excluded.iter().any(has) {
                return false;
            }
        }
        found
    })
}

/// Parse CXSMARTS, preserving supported CX metadata.
///
/// RDKit's next-release ring queries (`@{n}`, `jr:`) are not part of
/// [`CxSmarts`]; parse them with [`parse_cxsmarts_ring_query`].
pub fn parse_cxsmarts(input: &str) -> Result<CxSmarts, SmartsError> {
    let (base, cx) = split_cx(input);
    let mut out = CxSmarts::new(parse_smarts(base.trim())?);
    if let Some(cx) = cx {
        parse_cx_block(cx, &mut out, None);
    }
    Ok(out)
}

/// Parse (CX)SMARTS with RDKit's next-release ring queries: bond ring
/// counts `@{n}`, `@{n-}`, `@{-n}`, `@{n-m}` and CXSMARTS joint rings
/// `jr:`. Each `@{...}` must be an AND term of its bond (`C-@{2}C`,
/// `C=;@{1-}C`), not under `!` or `,` and not inside recursive SMARTS;
/// otherwise this is an error.
pub fn parse_cxsmarts_ring_query(input: &str) -> Result<CxRingQuery, SmartsError> {
    let (base, cx) = split_cx(input);
    let (query, bond_ring_counts) = crate::parser::parse_smarts_with_ring_counts(base.trim())?;
    let mut out = CxSmarts::new(query);
    let mut joint_rings = Vec::new();
    if let Some(cx) = cx {
        parse_cx_block(cx, &mut out, Some(&mut joint_rings));
    }
    Ok(CxRingQuery {
        cx: out,
        bond_ring_counts,
        joint_rings,
    })
}

fn split_cx(input: &str) -> (&str, Option<&str>) {
    let trimmed = input.trim();
    if let Some(start) = trimmed.find('|')
        && let Some(end_rel) = trimmed[start + 1..].find('|')
    {
        let end = start + 1 + end_rel;
        return (&trimmed[..start], Some(&trimmed[start + 1..end]));
    }
    (trimmed, None)
}

/// The atom-list field that bare `,`-separated atom indices continue.
enum AtomList {
    Radical(u8),
    /// The last `jr:` group.
    JointRing,
}

/// `joint_rings` is `None` when `jr:` fields are ignored ([`parse_cxsmarts`]).
fn parse_cx_block(
    cx: &str,
    out: &mut CxSmarts,
    mut joint_rings: Option<&mut Vec<JointRingConstraint>>,
) {
    let mut list: Option<AtomList> = None;
    for field in split_cx_fields(cx) {
        if field.len() >= 2 && field.starts_with('$') && field.ends_with('$') {
            parse_labels(&field[1..field.len() - 1], out);
            list = None;
        } else if let Some(rest) = field.strip_prefix("atomProp:") {
            parse_atom_props(rest, out);
            list = None;
        } else if let Some(rest) = field.strip_prefix("jr:") {
            list = joint_rings.as_deref_mut().map(|groups| {
                groups.push(JointRingConstraint::default());
                add_joint_ring_atom(rest, groups, out);
                AtomList::JointRing
            });
        } else if let Some(rest) = field.strip_prefix('^') {
            list = parse_radicals(rest, out).map(AtomList::Radical);
        } else if field
            .strip_prefix('-')
            .unwrap_or(&field)
            .bytes()
            .all(|b| b.is_ascii_digit())
            && !field.is_empty()
        {
            // `jr:0,1,-3` and `^1:0,2` continue their atom list after a `,`.
            match list {
                Some(AtomList::JointRing) => {
                    if let Some(groups) = joint_rings.as_deref_mut() {
                        add_joint_ring_atom(&field, groups, out);
                    }
                }
                Some(AtomList::Radical(class)) => {
                    if let Ok(atom) = field.parse::<usize>()
                        && atom < out.atom_radicals.len()
                    {
                        out.atom_radicals[atom] = Some(class);
                    }
                }
                None => {}
            }
        } else {
            list = None;
        }
    }
}

/// Add atom `raw` (`-N` for an excluded atom) to the last joint-ring group,
/// and require it to be a ring atom, as RDKit does.
fn add_joint_ring_atom(raw: &str, groups: &mut [JointRingConstraint], out: &mut CxSmarts) {
    let (excluded, digits) = match raw.strip_prefix('-') {
        Some(d) => (true, d),
        None => (false, raw),
    };
    let Ok(atom) = digits.parse::<usize>() else {
        return;
    };
    if atom >= out.query.atom_count() {
        return;
    }
    let named_before = groups
        .iter()
        .any(|c| c.joint.contains(&atom) || c.excluded.contains(&atom));
    if !named_before {
        let slot = &mut out.query.atoms[atom].query;
        let previous = std::mem::replace(slot, AtomQuery::Primitive(AtomPrimitive::Wildcard));
        *slot = AtomQuery::And(
            Box::new(previous),
            Box::new(AtomQuery::Primitive(AtomPrimitive::RingMembership(true))),
        );
    }
    let Some(group) = groups.last_mut() else {
        return;
    };
    if excluded {
        group.excluded.push(atom);
    } else {
        group.joint.push(atom);
    }
}

fn split_cx_fields(cx: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut current = String::new();
    let mut in_labels = false;
    for ch in cx.chars() {
        match ch {
            '$' => {
                in_labels = !in_labels;
                current.push(ch);
            }
            ',' if !in_labels => {
                if !current.is_empty() {
                    fields.push(current.trim().to_string());
                    current.clear();
                }
            }
            _ => current.push(ch),
        }
    }
    if !current.is_empty() {
        fields.push(current.trim().to_string());
    }
    fields
}

fn parse_labels(labels: &str, out: &mut CxSmarts) {
    for (i, label) in labels.split(';').enumerate().take(out.atom_labels.len()) {
        if !label.is_empty() {
            out.atom_labels[i] = Some(unescape_cx_value(label));
        }
    }
}

fn parse_atom_props(props: &str, out: &mut CxSmarts) {
    for prop in props.split(':') {
        let mut parts = prop.splitn(3, '.');
        let (Some(atom_raw), Some(key), Some(value)) = (parts.next(), parts.next(), parts.next())
        else {
            continue;
        };
        let Ok(atom) = atom_raw.parse::<usize>() else {
            continue;
        };
        if atom >= out.query.atom_count() {
            continue;
        }
        out.atom_props.push(CxQueryAtomProp {
            atom,
            key: unescape_cx_value(key),
            value: unescape_cx_value(value),
        });
    }
}

/// `^class:atoms`; returns the class so later bare atom indices continue it.
fn parse_radicals(rest: &str, out: &mut CxSmarts) -> Option<u8> {
    let (class_raw, atom_raw) = rest.split_once(':')?;
    let class = class_raw.parse::<u8>().ok()?;
    // Fields are split at `,`: only the first atom is in this field.
    if let Ok(atom) = atom_raw.trim().parse::<usize>()
        && atom < out.atom_radicals.len()
    {
        out.atom_radicals[atom] = Some(class);
    }
    Some(class)
}

fn unescape_cx_value(value: &str) -> String {
    let mut out = String::new();
    let mut escape = false;
    for ch in value.chars() {
        if escape {
            out.push(ch);
            escape = false;
        } else if ch == '\\' {
            escape = true;
        } else {
            out.push(ch);
        }
    }
    if escape {
        out.push('\\');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondPrimitive, BondQuery};

    #[test]
    fn parse_cxsmarts_preserves_metadata() {
        let cx = parse_cxsmarts("[#6]~[#8] |$C1;O2$,atomProp:1.role.acceptor,^2:0|").unwrap();
        assert_eq!(cx.query.atom_count(), 2);
        assert_eq!(cx.atom_labels[0].as_deref(), Some("C1"));
        assert_eq!(cx.atom_labels[1].as_deref(), Some("O2"));
        assert_eq!(cx.atom_props[0].key, "role");
        assert_eq!(cx.atom_radicals[0], Some(2));
        assert!(matches!(
            cx.query.bonds[0].query,
            BondQuery::Primitive(BondPrimitive::Any) | BondQuery::Any
        ));
    }

    #[test]
    fn bug1_cxsmarts_trailing_backslash_preservation() {
        // BUG #1 Fix Verification: trailing backslashes in labels should be preserved
        // Input: "label\\" (escaped form) -> should parse to "label\" (single backslash)
        let cx = parse_cxsmarts(r#"[#6] |$label\\$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("label\\"),
            "Trailing backslash should be preserved after unescape"
        );
    }

    #[test]
    fn bug1_cxsmarts_double_trailing_backslash() {
        // More complex case: label with backslash in middle and at end
        // "C\\label\\" in escaped form -> "C\label\" after unescape
        let cx = parse_cxsmarts(r#"[#6] |$C\\label\\$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("C\\label\\"),
            "Both backslashes should be preserved"
        );
    }

    #[test]
    fn bug1_cxsmarts_escaped_comma_with_trailing_backslash() {
        // Test that escaped comma doesn't interfere with trailing backslash handling
        // Label with escaped comma and trailing backslash
        let cx = parse_cxsmarts(r#"[#6] |$label\,end\\$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("label,end\\"),
            "Escaped comma and trailing backslash should both be preserved"
        );
    }

    fn ring_query(s: &str) -> CxRingQuery {
        parse_cxsmarts_ring_query(s).unwrap()
    }

    fn cx_matches(cxsmarts: &str, smiles: &str) -> Vec<Vec<u32>> {
        let cx = ring_query(cxsmarts);
        let mol = chematic_smiles::parse(smiles).unwrap();
        let mut out: Vec<Vec<u32>> = cx
            .find_matches(&mol, &MatchConfig::default())
            .into_iter()
            .map(|m| (0..cx.cx.query.atom_count()).map(|q| m[&q].0).collect())
            .collect();
        out.sort();
        out
    }

    #[test]
    fn joint_ring_field_parses_groups_and_ring_queries() {
        let cx = ring_query("CCCC |jr:0,1,2,-3,jr:1,3|");
        // The plain CXSMARTS parser ignores `jr:`, as before.
        assert_eq!(
            parse_cxsmarts("CCCC |jr:0,1|").unwrap(),
            parse_cxsmarts("CCCC").unwrap()
        );
        assert_eq!(
            cx.joint_rings,
            vec![
                JointRingConstraint {
                    joint: vec![0, 1, 2],
                    excluded: vec![3]
                },
                JointRingConstraint {
                    joint: vec![1, 3],
                    excluded: vec![]
                },
            ]
        );
        // Every named atom becomes a ring atom.
        let mol = chematic_smiles::parse("CCCC").unwrap();
        assert!(cx.find_matches(&mol, &MatchConfig::default()).is_empty());
    }

    #[test]
    fn joint_rings_match_like_rdkit() {
        // Biphenyl-like: C-C across the linker joins two rings.
        let biphenyl = "c1ccccc1-c1ccccc1";
        // Atoms 0 and 1 in one ring: only ring bonds, never the linker.
        assert_eq!(cx_matches("c-,:c |jr:0,1|", biphenyl).len(), 12);
        assert_eq!(cx_matches("c-c", biphenyl).len(), 1);
        assert!(cx_matches("c-c |jr:0,1|", biphenyl).is_empty());
        // Atom 1 in a ring, but not the ring of atom 0: the linker only.
        assert_eq!(cx_matches("c~c |jr:0,-1|", biphenyl), vec![vec![5, 6]]);
        // Naphthalene: the fusion atoms share a ring with both neighbours.
        let naph = "c1ccc2ccccc2c1";
        // 8 edge atoms with their two neighbours, plus 2 of the 3 neighbour
        // pairs around each fusion atom (one pair spans both rings).
        assert_eq!(cx_matches("c(:c):c |jr:1,0,2|", naph).len(), 12);
        // An excluded atom in a ring shared by the joint atoms fails it,
        // even when another shared ring would not contain it.
        assert!(cx_matches("c1ccc2ccccc12 |jr:3,8,-0|", naph).is_empty());
        // The check runs before uniquify: of the two mappings of a ring
        // bond in `C~C |jr:0,-1|` both fail, of the linker both pass.
        assert_eq!(cx_matches("[#6]~[#6] |jr:0,-1|", biphenyl).len(), 1);
        // Uniquify keeps the passing orientation of a mixed bond: the
        // excluded atom must be the ring atom off the joint atom's ring.
        assert_eq!(
            cx_matches("[#6;R]~[#6] |jr:0,-1|", "C1CC1C1CC1"),
            vec![vec![2, 3]]
        );
        // No `jr:` field: plain SMARTS matching.
        assert_eq!(cx_matches("c-c |$a;b$|", biphenyl).len(), 1);
    }

    #[test]
    fn joint_ring_edge_cases() {
        // Out-of-range and malformed atoms are ignored; a bare index after
        // an unrelated field continues nothing.
        let cx = ring_query("CC |jr:0,7,-x,atomProp:0.a.b,1|");
        assert_eq!(
            cx.joint_rings,
            vec![JointRingConstraint {
                joint: vec![0],
                excluded: vec![]
            }]
        );
        // `max_matches` counts matches that pass the ring check.
        let cx = ring_query("c~c |jr:0,1|");
        let mol = chematic_smiles::parse("c1ccccc1-c1ccccc1").unwrap();
        let config = MatchConfig {
            max_matches: Some(3),
            ..MatchConfig::default()
        };
        assert_eq!(cx.find_matches(&mol, &config).len(), 3);
        let config = MatchConfig {
            uniquify: false,
            ..MatchConfig::default()
        };
        assert_eq!(cx.find_matches(&mol, &config).len(), 24);
        // An excluded-only group constrains nothing but ring membership:
        // every bond of methylcyclopropane has a ring atom.
        let cx = ring_query("C~C |jr:-1|");
        let mol = chematic_smiles::parse("CC1CC1").unwrap();
        assert_eq!(cx.find_matches(&mol, &MatchConfig::default()).len(), 4);
    }

    #[test]
    fn joint_ring_groups_combine_and_fall_back_to_symmetrized_sssr() {
        // A group with joint atoms plus an excluded-only group.
        let cx = ring_query("c~c |jr:0,1,jr:-1,jr:x|");
        assert_eq!(cx.joint_rings.len(), 3);
        let mol = chematic_smiles::parse("c1ccccc1-c1ccccc1").unwrap();
        assert_eq!(cx.find_matches(&mol, &MatchConfig::default()).len(), 12);
        // Past the relevant-cycle cap: the symmetrized SSSR, which equals the
        // relevant cycles of cubane.
        let cubane = chematic_smiles::parse("C12C3C4C1C5C2C3C45").unwrap();
        assert_eq!(
            target_rings(&cubane, 0).len(),
            target_rings(&cubane, MAX_RELEVANT_CYCLES).len()
        );
    }

    #[test]
    fn bond_ring_counts_parse_like_rdkit() {
        let counts = |s: &str| {
            ring_query(s)
                .bond_ring_counts
                .iter()
                .map(|c| (c.bond, c.min, c.max))
                .collect::<Vec<_>>()
        };
        assert_eq!(counts("C@{2}C"), vec![(0, 2, Some(2))]);
        assert_eq!(counts("C@{12}C"), vec![(0, 12, Some(12))]);
        assert_eq!(counts("C@{1-2}C"), vec![(0, 1, Some(2))]);
        assert_eq!(counts("C@{-1}C"), vec![(0, 0, Some(1))]);
        assert_eq!(counts("C@{2-}C"), vec![(0, 2, None)]);
        assert_eq!(counts("CC-;@{2}C"), vec![(1, 2, Some(2))]);
        // AND terms intersect.
        assert_eq!(counts("C@{1-}&@{-2}&@{-3}C"), vec![(0, 1, Some(2))]);
        assert_eq!(counts("C@{-3}@{2-}C"), vec![(0, 2, Some(3))]);
        // Ring closures and branches keep their own bond.
        assert_eq!(counts("C1CC@{2}1"), vec![(2, 2, Some(2))]);
        assert_eq!(counts("C@{1}1CC1"), vec![(2, 1, Some(1))]);
        assert_eq!(counts("C(@{0}C)C"), vec![(0, 0, Some(0))]);
        // The query graph holds the plain ring query in their place.
        let q = ring_query("C-@{2}C").cx.query;
        assert_eq!(
            q.bonds[0].query,
            BondQuery::And(
                Box::new(BondQuery::Primitive(BondPrimitive::Single)),
                Box::new(BondQuery::Primitive(BondPrimitive::Ring))
            )
        );
        let bond = |s: &str| ring_query(s).cx.query.bonds[0].query.clone();
        assert_eq!(
            bond("C@{0}C"),
            BondQuery::Not(Box::new(BondQuery::Primitive(BondPrimitive::Ring)))
        );
        assert_eq!(bond("C@{-2}C"), BondQuery::Primitive(BondPrimitive::Any));
        assert_eq!(
            bond("C@{3-2}C"),
            BondQuery::Not(Box::new(BondQuery::Primitive(BondPrimitive::Any)))
        );
        assert_eq!(bond("C@C"), BondQuery::Primitive(BondPrimitive::Ring));
        // Malformed, negated, OR-ed and recursive terms are errors, and plain
        // SMARTS does not accept `@{`.
        for bad in [
            "C@{}C",
            "C@{-}C",
            "C@{2C",
            "C@{a}C",
            "C!@{2}C",
            "C!!@{2}C",
            "C@{1},=C",
            "C=,@{1}C",
            "C@{1}C!@{2}C",
            "C!@{1}C@{2}C",
            "[C;$(C@{2}C)]",
        ] {
            assert!(
                parse_cxsmarts_ring_query(bad).is_err(),
                "{bad} should be an error"
            );
        }
        assert!(parse_cxsmarts("C@{2}C").is_err());
        assert!(crate::parse_smarts("C@{2}C").is_err());
    }

    #[test]
    fn bond_ring_counts_match_fusion_bonds() {
        let count = |s: &str, smiles: &str| cx_matches(s, smiles).len();
        // Naphthalene: one fusion bond in two rings, ten bonds in one.
        let naph = "c1ccc2ccccc2c1";
        assert_eq!(count("*@{2}*", naph), 1);
        assert_eq!(count("*@{1}*", naph), 10);
        assert_eq!(count("*@{2-}*", naph), 1);
        assert_eq!(count("*@{-1}*", naph), 10);
        assert_eq!(count("*@{0}*", "CCc1ccccc1"), 2);
        assert_eq!(count("*@{1-2}*", "CCc1ccccc1"), 6);
        assert_eq!(count("*@{3-2}*", naph), 0);
        // Combined with `jr:`.
        assert_eq!(count("c@{2}c |jr:0,1|", naph), 1);
        // A dative bond is in no ring.
        assert_eq!(count("[N]@{0}[Pt]", "C1CC[N]1->[Pt]"), 1);
    }

    #[test]
    fn radical_atom_list_continues_after_comma() {
        let cx = parse_cxsmarts("CCC |^1:0,2|").unwrap();
        assert_eq!(cx.atom_radicals, vec![Some(1), None, Some(1)]);
        // Malformed radical and atom-property entries are skipped.
        let cx = parse_cxsmarts("CC |^x:0,^1:9,atomProp:0:0.k:x.k.v:9.k.v:1.k.v|").unwrap();
        assert_eq!(cx.atom_radicals, vec![None, None]);
        assert_eq!(cx.atom_props.len(), 1);
        assert_eq!(cx.atom_props[0].atom, 1);
    }

    #[test]
    fn empty_cx_label_field_is_ignored_without_panicking() {
        let cx = parse_cxsmarts("C |$|").unwrap();
        assert_eq!(cx.query.atom_count(), 1);
        assert!(cx.atom_labels.iter().all(Option::is_none));
    }
}
