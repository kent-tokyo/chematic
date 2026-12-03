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
pub struct JointRingConstraint {
    /// Query atoms that must share a ring.
    pub joint: Vec<usize>,
    /// Query atoms that must not lie in any ring shared by all `joint` atoms.
    pub excluded: Vec<usize>,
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
    /// `jr:` joint-ring constraints, checked by [`CxSmarts::find_matches`].
    pub joint_rings: Vec<JointRingConstraint>,
}

impl CxSmarts {
    fn new(query: QueryMolecule) -> Self {
        let n = query.atom_count();
        Self {
            query,
            atom_labels: vec![None; n],
            atom_props: Vec::new(),
            atom_radicals: vec![None; n],
            joint_rings: Vec::new(),
        }
    }

    /// All matches of the query in `mol` that also satisfy the
    /// [`joint_rings`](Self::joint_rings) constraints, like RDKit's
    /// substructure search with a CXSMARTS query. Without `jr:` fields this
    /// is [`crate::find_matches_perceived`].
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
        if self.joint_rings.iter().all(|c| c.joint.is_empty()) {
            return crate::find_matches_perceived(&self.query, mol, config);
        }
        let raw = crate::find_matches_perceived(
            &self.query,
            mol,
            &MatchConfig {
                max_matches: None,
                uniquify: false,
                ..config.clone()
            },
        );
        let rings = target_ring_members(mol, MAX_RELEVANT_CYCLES);
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        for m in raw {
            if !joint_rings_hold(&self.joint_rings, &m, &rings) {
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

/// Above this many relevant cycles `jr:` uses the symmetrized SSSR.
const MAX_RELEVANT_CYCLES: usize = 100_000;

/// Per target atom, the sorted indices of the rings containing it.
fn target_ring_members(mol: &Molecule, max_cycles: usize) -> Vec<Vec<u32>> {
    let rings: Vec<Vec<AtomIdx>> = chematic_perception::relevant_cycles(mol, max_cycles)
        .unwrap_or_else(|_| {
            chematic_perception::find_symmetrized_sssr(mol)
                .rings()
                .to_vec()
        });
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
pub fn parse_cxsmarts(input: &str) -> Result<CxSmarts, SmartsError> {
    let (base, cx) = split_cx(input);
    let mut out = CxSmarts::new(parse_smarts(base.trim())?);
    if let Some(cx) = cx {
        parse_cx_block(cx, &mut out);
    }
    Ok(out)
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
    JointRing(usize),
}

fn parse_cx_block(cx: &str, out: &mut CxSmarts) {
    let mut list: Option<AtomList> = None;
    for field in split_cx_fields(cx) {
        if field.len() >= 2 && field.starts_with('$') && field.ends_with('$') {
            parse_labels(&field[1..field.len() - 1], out);
            list = None;
        } else if let Some(rest) = field.strip_prefix("atomProp:") {
            parse_atom_props(rest, out);
            list = None;
        } else if let Some(rest) = field.strip_prefix("jr:") {
            out.joint_rings.push(JointRingConstraint::default());
            let index = out.joint_rings.len() - 1;
            add_joint_ring_atom(rest, index, out);
            list = Some(AtomList::JointRing(index));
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
                Some(AtomList::JointRing(index)) => add_joint_ring_atom(&field, index, out),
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

/// Add atom `raw` (`-N` for an excluded atom) to joint-ring group `index`,
/// and require it to be a ring atom, as RDKit does.
fn add_joint_ring_atom(raw: &str, index: usize, out: &mut CxSmarts) {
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
    let named_before = out
        .joint_rings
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
    let group = &mut out.joint_rings[index];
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

    fn cx_matches(cxsmarts: &str, smiles: &str) -> Vec<Vec<u32>> {
        let cx = parse_cxsmarts(cxsmarts).unwrap();
        let mol = chematic_smiles::parse(smiles).unwrap();
        let mut out: Vec<Vec<u32>> = cx
            .find_matches(&mol, &MatchConfig::default())
            .into_iter()
            .map(|m| (0..cx.query.atom_count()).map(|q| m[&q].0).collect())
            .collect();
        out.sort();
        out
    }

    #[test]
    fn joint_ring_field_parses_groups_and_ring_queries() {
        let cx = parse_cxsmarts("CCCC |jr:0,1,2,-3,jr:1,3|").unwrap();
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
        let cx = parse_cxsmarts("CC |jr:0,7,-x,atomProp:0.a.b,1|").unwrap();
        assert_eq!(
            cx.joint_rings,
            vec![JointRingConstraint {
                joint: vec![0],
                excluded: vec![]
            }]
        );
        // `max_matches` counts matches that pass the ring check.
        let cx = parse_cxsmarts("c~c |jr:0,1|").unwrap();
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
        let cx = parse_cxsmarts("C~C |jr:-1|").unwrap();
        let mol = chematic_smiles::parse("CC1CC1").unwrap();
        assert_eq!(cx.find_matches(&mol, &MatchConfig::default()).len(), 4);
    }

    #[test]
    fn joint_ring_groups_combine_and_fall_back_to_symmetrized_sssr() {
        // A group with joint atoms plus an excluded-only group.
        let cx = parse_cxsmarts("c~c |jr:0,1,jr:-1,jr:x|").unwrap();
        assert_eq!(cx.joint_rings.len(), 3);
        let mol = chematic_smiles::parse("c1ccccc1-c1ccccc1").unwrap();
        assert_eq!(cx.find_matches(&mol, &MatchConfig::default()).len(), 12);
        // Past the relevant-cycle cap: the symmetrized SSSR, which equals the
        // relevant cycles of cubane.
        let cubane = chematic_smiles::parse("C12C3C4C1C5C2C3C45").unwrap();
        assert_eq!(
            target_ring_members(&cubane, 0),
            target_ring_members(&cubane, MAX_RELEVANT_CYCLES)
        );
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
