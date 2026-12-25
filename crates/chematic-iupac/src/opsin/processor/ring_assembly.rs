//! `ComponentProcessor.processRingAssemblies`: "biphenyl", "2,2'-bipyridine".

use crate::opsin::Error;
use crate::opsin::build_state::{BuildState, WarningKind};
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::{AtomId, FragId};
use crate::opsin::tree::NodeId;

impl BuildState {
    pub(crate) fn process_ring_assemblies(&mut self, element: NodeId) -> Result<()> {
        for multiplier in self
            .mol
            .tree
            .children_named(element, "ringAssemblyMultiplier")
        {
            self.ring_assembly(multiplier)?;
        }
        Ok(())
    }

    /// The pairs of locants at which successive rings are joined.
    fn joining_locants(&mut self, multiplier: NodeId, rings: usize) -> Result<Vec<[String; 2]>> {
        let tree = &self.mol.tree;
        let Some(locant) = tree
            .previous_sibling(multiplier)
            .filter(|&p| matches!(tree.name(p), "colonOrSemiColonDelimitedLocant" | "locant"))
        else {
            return Ok(Vec::new());
        };
        let text = tree.value(locant);
        let mut joins = Vec::new();
        if tree.attr(locant, "type") == Some("orthoMetaPara") {
            joins.push(["1".to_string(), "1'".to_string()]);
            for i in 1..rings.saturating_sub(1) {
                joins.push([
                    format!("{text}{}", "'".repeat(i)),
                    format!("1{}", "'".repeat(i + 1)),
                ]);
            }
        } else {
            let text = superscript_to_primes(text.strip_suffix('-').unwrap_or(&text));
            let per_ring: Vec<&str> = text.split([':', ';']).collect();
            if per_ring.len() + 1 != rings {
                return Err(Error::new(format!(
                    "Disagreement between number of locants({text}) and ring assembly \
                     multiplier: {rings}"
                )));
            }
            // A single locant says nothing about how the rings are connected.
            if per_ring.len() == 1 && !per_ring[0].contains(',') {
                return Ok(joins);
            }
            for pair in per_ring {
                match pair.split(',').collect::<Vec<_>>()[..] {
                    [a, b] => joins.push([a.to_string(), b.to_string()]),
                    _ => {
                        return Err(Error::new(format!(
                            "missing locant, expected 2 locants: {pair}"
                        )));
                    }
                }
            }
        }
        self.mol.tree.detach(locant);
        Ok(joins)
    }

    /// The elements to apply to the ring before it is copied, moved into a
    /// substituent of their own.
    fn assembly_contents(
        &mut self,
        multiplier: NodeId,
        joins: usize,
        out_atoms: usize,
    ) -> Result<NodeId> {
        let content = self.mol.tree.create("substituent", "");
        let tree = &mut self.mol.tree;
        let mut group_found = false;
        let mut inline_seen = out_atoms > 0;
        let mut current = tree.next_sibling(multiplier);
        while let Some(element) = current {
            let next = tree.next_sibling(element);
            let take = if !group_found {
                group_found = tree.name(element) == "group";
                true
            } else if tree.name(element) == "suffix" {
                let kind = tree.attr(element, "type");
                if kind == Some("charge") && tree.attr(element, "locant").is_none() {
                    true
                } else if !inline_seen
                    && kind == Some("inline")
                    && tree.attr(element, "multiplied").is_none()
                    && (tree.attr(element, "locant").is_none()
                        || (tree.attr(multiplier, "value") == Some("2") && joins == 0))
                {
                    inline_seen = true;
                    true
                } else {
                    false
                }
            } else {
                tree.name(element) == "unsaturator" && tree.attr(element, "locant").is_none()
            };
            if !take {
                break;
            }
            tree.detach(element);
            tree.add_child(content, element);
            current = next;
        }
        let parent = tree.parent(multiplier).ok_or_else(missing)?;
        if tree.name(parent) != "substituent"
            && tree
                .children_named(parent, "suffix")
                .iter()
                .any(|&s| tree.attr(s, "type") == Some("inline"))
        {
            return Err(Error::new(
                "Unexpected radical adding suffix on ring assembly",
            ));
        }
        Ok(content)
    }

    /// Brackets that disambiguate, as in "bi(cyclohexyl)".
    fn bracketed_contents(&mut self, open: NodeId) -> NodeId {
        let content = self.mol.tree.create("substituent", "");
        let tree = &mut self.mol.tree;
        let mut next = tree.next_sibling(open);
        tree.detach(open);
        while let Some(element) = next {
            next = tree.next_sibling(element);
            tree.detach(element);
            if tree.name(element) == "structuralCloseBracket" {
                break;
            }
            tree.add_child(content, element);
        }
        content
    }

    fn assembly_atom(&self, frag: FragId, locant: &str) -> Result<AtomId> {
        self.mol.require_locant(frag, locant)
    }

    fn ring_assembly(&mut self, multiplier: NodeId) -> Result<()> {
        let rings: usize = self
            .mol
            .tree
            .attr(multiplier, "value")
            .and_then(|v| v.parse().ok())
            .filter(|&n| (2..=100).contains(&n))
            .ok_or_else(|| Error::new("Unsupported ring assembly multiplier"))?;
        let joins = self.joining_locants(multiplier, rings)?;
        let tree = &self.mol.tree;
        let group = tree
            .next_sibling_named(multiplier, "group")
            .ok_or_else(missing)?;
        let frag = self.mol.group_frag(group)?;
        let next = tree.next_sibling(multiplier).ok_or_else(missing)?;
        let content = if tree.name(next) == "structuralOpenBracket" {
            self.bracketed_contents(next)
        } else {
            let out_atoms = self.mol.frag(frag).out_atoms.len();
            self.assembly_contents(multiplier, joins.len(), out_atoms)?
        };
        let suffixes = self.mol.tree.children_named(content, "suffix");
        self.resolve_suffixes(group, &suffixes)?;
        let frag = self.mol.group_frag(group)?;
        let order = match self.mol.frag(frag).out_atoms.as_slice() {
            [] => 1,
            [out] => out.valency,
            _ => {
                return Err(Error::new(
                    "Ring assembly fragment should have one or no OutAtoms; not more than one!",
                ));
            }
        };
        let out_atoms = self.mol.frag(frag).out_atoms.len();
        let by_suffix = joins.is_empty() && rings == 2 && out_atoms == 1;
        if !by_suffix && out_atoms == 1 {
            self.mol.remove_out_atom(frag, 0);
        }
        self.resolve_locanted_features(content)?;
        self.resolve_unlocanted_features(content)?;
        self.mol.tree.detach(group);
        self.mol.tree.insert_after(multiplier, group);
        if by_suffix {
            self.join_by_suffix(frag, order)?;
        } else {
            self.join_ring_copies(group, frag, &joins, rings, order)?;
        }
        for atom in self.mol.frag(frag).atoms.clone() {
            for locant in self.mol.atom(atom).locants().to_vec() {
                if let Some((base, primes)) = primed_locant(&locant) {
                    self.mol.add_locant(atom, format!("{}^{base}", primes + 1));
                }
            }
        }
        let name = self.mol.tree.value(multiplier) + &self.mol.tree.value(group);
        self.mol.tree.set_value(group, name);
        let tree = &self.mol.tree;
        if let Some(open) = tree
            .previous_sibling(multiplier)
            .filter(|&p| tree.name(p) == "structuralOpenBracket")
        {
            let close = tree
                .next_sibling_named(open, "structuralCloseBracket")
                .ok_or_else(missing)?;
            self.mol.tree.detach(close);
            self.mol.tree.detach(open);
        }
        self.mol.tree.detach(multiplier);
        Ok(())
    }
    /// Two rings joined at the one radical each of them has.
    fn join_by_suffix(&mut self, frag: FragId, order: i32) -> Result<()> {
        let copy = self.mol.copy_fragment(frag, 1)?;
        let parent_atom = self
            .mol
            .frag(frag)
            .out_atoms
            .first()
            .ok_or_else(missing)?
            .atom;
        let copy_atom = self
            .mol
            .frag(copy)
            .out_atoms
            .first()
            .ok_or_else(missing)?
            .atom;
        self.mol.remove_out_atom(frag, 0);
        self.mol.remove_out_atom(copy, 0);
        self.mol
            .incorporate_bonded(copy, copy_atom, frag, parent_atom, order)?;
        Ok(())
    }
    fn join_ring_copies(
        &mut self,
        group: NodeId,
        frag: FragId,
        joins: &[[String; 2]],
        rings: usize,
        order: i32,
    ) -> Result<()> {
        let mut copies = Vec::with_capacity(rings - 1);
        for i in 1..rings {
            copies.push(self.mol.copy_fragment(frag, i)?);
        }
        let mut last = None;
        for (i, copy) in copies.into_iter().enumerate() {
            let (on_parent, on_copy) = match joins.get(i) {
                Some([first, second]) => {
                    let on_parent = self.assembly_atom(frag, first)?;
                    let on_copy = match self.assembly_atom(copy, second) {
                        Ok(atom) => atom,
                        Err(error) if rings == 2 && !second.ends_with('\'') => self
                            .mol
                            .atom_by_locant(copy, &format!("{second}'"))
                            .ok_or(error)?,
                        Err(error) => return Err(error),
                    };
                    (on_parent, on_copy)
                }
                None => {
                    let parent = last.unwrap_or(frag);
                    let on_parent = self.mol.substitutable_atoms(parent, order);
                    let on_copy = self.mol.substitutable_atoms(copy, order);
                    let (Some(&a), Some(&b)) = (on_parent.first(), on_copy.first()) else {
                        return Err(Error::new(
                            "Unable to find suitable atom for unlocanted ring assembly \
                             construction",
                        ));
                    };
                    for atoms in [&on_parent, &on_copy] {
                        if self.mol.is_substitution_ambiguous(atoms, 1) {
                            let name = self.mol.tree.value(group);
                            self.warn(
                                WarningKind::AppearsAmbiguous,
                                format!("Choice of atoms to form ring assembly: {name}"),
                            );
                        }
                    }
                    last = Some(copy);
                    (a, b)
                }
            };
            // Unlocanted rings chain on from the previous copy, which is
            // part of the assembly by now.
            let host = if self.mol.atom(on_parent).frag == frag {
                frag
            } else {
                return Err(Error::new("toAtom was not associated with parentFrag!"));
            };
            self.mol
                .incorporate_bonded(copy, on_copy, host, on_parent, order)?;
        }
        Ok(())
    }
}

/// `2^4` becomes `4'`.
fn superscript_to_primes(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(caret) = rest.find('^') {
        let before = &rest[..caret];
        let ring_at = before.trim_end_matches(|c: char| c.is_ascii_digit()).len();
        let after = &rest[caret + 1..];
        let mut end = after
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(after.len());
        let ring = before[ring_at..].parse::<usize>().ok();
        match ring.filter(|&r| (1..=100).contains(&r) && end > 0) {
            Some(ring) => {
                if after[end..].starts_with(|c: char| c.is_ascii_lowercase()) {
                    end += 1;
                }
                out.push_str(&before[..ring_at]);
                out.push_str(&after[..end]);
                out.push_str(&"'".repeat(ring - 1));
                rest = &after[end..];
            }
            None => {
                out.push_str(&rest[..=caret]);
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// `4a''` into `4a` and its number of primes.
fn primed_locant(locant: &str) -> Option<(&str, usize)> {
    let base = locant.trim_end_matches('\'');
    let number = base
        .strip_suffix(|c: char| c.is_ascii_lowercase())
        .unwrap_or(base);
    (!number.is_empty() && !number.starts_with('0') && number.bytes().all(|b| b.is_ascii_digit()))
        .then(|| (base, locant.len() - base.len()))
}
