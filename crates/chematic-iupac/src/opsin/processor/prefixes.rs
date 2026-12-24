//! Detachable prefixes (hydro, subtractive, ring bridges) written away from
//! the group they apply to.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

fn is_biochemical(kind: Option<&str>, subtype: Option<&str>) -> bool {
    subtype == Some("biochemical") || matches!(kind, Some("carbohydrate" | "aminoAcid"))
}

impl BuildState {
    pub(crate) fn contains_cyclic_atoms(&self, group: NodeId) -> Result<bool> {
        let frag = self.mol.group_frag(group)?;
        Ok(self
            .mol
            .frag(frag)
            .atoms
            .iter()
            .any(|&a| self.mol.atom(a).in_cycle))
    }

    /// Move a substituent's prefixes to the front of `target`'s substituent,
    /// and any stereochemistry before them to the adjacent one.
    fn move_prefixes(
        &mut self,
        substituent: NodeId,
        target: NodeId,
        adjacent: NodeId,
        movable: &[&str],
    ) -> Result<()> {
        let tree = &mut self.mol.tree;
        let destination = tree
            .parent(target)
            .ok_or_else(|| Error::new("Group without a parent"))?;
        let mut in_prefix = true;
        for child in tree.children(substituent).to_vec().into_iter().rev() {
            let name = tree.name(child);
            if name == "hyphen" {
                continue;
            }
            if destination == adjacent || (in_prefix && movable.contains(&name)) {
                tree.detach(child);
                tree.insert_child(destination, 0, child);
            } else if name == "stereoChemistry" {
                in_prefix = false;
                tree.detach(child);
                tree.insert_child(adjacent, 0, child);
            } else {
                return Err(Error::new(format!(
                    "Unexpected term found before detachable prefix: {}",
                    tree.value(child)
                )));
            }
        }
        tree.detach(substituent);
        Ok(())
    }

    fn next_after(&self, substituent: NodeId, what: &str) -> Result<NodeId> {
        self.mol
            .tree
            .next_sibling(substituent)
            .ok_or_else(|| Error::new(format!("Unable to find group for: {what} to apply to!")))
    }

    pub(crate) fn move_hydro_substituent(&mut self, substituent: NodeId) -> Result<bool> {
        let tree = &self.mol.tree;
        let Some(&first_hydro) = tree.children_named(substituent, "hydro").first() else {
            return Ok(false);
        };
        let none = || Error::new("Cannot find ring for hydro substituent to apply to");
        let adjacent = tree.next_sibling(substituent).ok_or_else(none)?;
        let mut target = None;
        if let Some(ring) = tree.first_child_named(adjacent, "group")
            && self.contains_cyclic_atoms(ring)?
        {
            let locanted_hydro = tree
                .previous_sibling(first_hydro)
                .is_some_and(|l| tree.name(l) == "locant" && !tree.value(l).contains(','));
            if locanted_hydro {
                target = Some(ring);
            } else if let Some(locant) = tree.previous_sibling_named(ring, "locant") {
                // Was the group expecting that locant, as in 2-furyl?
                if let Some(expected) = tree.attr(ring, "frontLocantsExpected") {
                    let value = tree.value(locant);
                    if expected.split(',').any(|e| e == value) {
                        target = Some(ring);
                    }
                }
                if tree.attr(ring, "subType") == Some("fusionRing")
                    && matches!(tree.value(ring).as_str(), "benzo" | "benz")
                    && tree
                        .next_sibling(ring)
                        .is_none_or(|n| tree.name(n) != "fusion")
                {
                    target = Some(ring);
                }
            } else {
                target = Some(ring);
            }
        }
        if target.is_none() {
            // The last ring after this substituent.
            let parent = tree.parent(substituent).ok_or_else(none)?;
            for &sibling in tree.children(parent).iter().rev() {
                if sibling == substituent {
                    break;
                }
                if let Some(ring) = tree.first_child_named(sibling, "group")
                    && self.contains_cyclic_atoms(ring)?
                {
                    target = Some(ring);
                    break;
                }
            }
        }
        let target = target.ok_or_else(none)?;
        self.move_prefixes(substituent, target, adjacent, &["hydro"])?;
        Ok(true)
    }

    pub(crate) fn move_subtractive_prefix(&mut self, substituent: NodeId) -> Result<bool> {
        let tree = &self.mol.tree;
        let Some(&prefix) = tree
            .children_named(substituent, "subtractivePrefix")
            .first()
        else {
            return Ok(false);
        };
        let what = tree.value(prefix);
        let adjacent = self.next_after(substituent, &what)?;
        let mut biochemical = None;
        let mut standard = None;
        let mut next = Some(adjacent);
        while let Some(element) = next {
            if let Some(group) = tree.first_child_named(element, "group") {
                if is_biochemical(tree.attr(group, "type"), tree.attr(group, "subType")) {
                    biochemical = Some(group);
                    if tree.previous_sibling_named(group, "locant").is_none() {
                        break;
                    }
                } else {
                    standard = Some(group);
                }
            }
            next = tree.next_sibling(element);
        }
        let target = biochemical
            .or(standard)
            .ok_or_else(|| Error::new(format!("Unable to find group for: {what} to apply to!")))?;
        self.move_prefixes(substituent, target, adjacent, &["subtractivePrefix"])?;
        Ok(true)
    }

    pub(crate) fn move_ring_bridge(&mut self, substituent: NodeId) -> Result<bool> {
        let tree = &self.mol.tree;
        let Some(&bridge) = tree.children_named(substituent, "fusedRingBridge").first() else {
            return Ok(false);
        };
        let what = tree.value(bridge);
        let adjacent = self.next_after(substituent, &what)?;
        let mut target = None;
        let mut standard = None;
        let mut next = Some(adjacent);
        while let Some(element) = next {
            if let Some(group) = tree.first_child_named(element, "group") {
                if self.contains_cyclic_atoms(group)?
                    && tree.previous_sibling_named(group, "locant").is_none()
                {
                    target = Some(group);
                    break;
                }
                standard = Some(group);
            }
            next = tree.next_sibling(element);
        }
        let target = target
            .or(standard)
            .ok_or_else(|| Error::new(format!("Unable to find group for: {what} to apply to!")))?;
        self.move_prefixes(
            substituent,
            target,
            adjacent,
            &[
                "fusedRingBridge",
                "colonOrSemiColonDelimitedLocant",
                "locant",
            ],
        )?;
        Ok(true)
    }
}
